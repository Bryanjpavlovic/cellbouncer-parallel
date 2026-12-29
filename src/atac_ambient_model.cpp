// Called-cell ATAC candidate-keyed likelihood on linked physical fragments.
// The complete donor likelihood vector is retained for each fragment. Re-keying
// that same vector by assignment or source does not change it: 0.05 + K*(0.95/K)
// is exactly one observation, not K independent fragments. Each candidate has
// its own profiled contamination fraction and, for distinct parents, balance.
#include <algorithm>
#include <array>
#include <cmath>
#include <chrono>
#include <cerrno>
#include <cstdlib>
#include "identity_file_sha256.h"
#include <sys/file.h>
#include <sys/wait.h>
#include <cstdint>
#include <cstring>
#include <fcntl.h>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>
#include <omp.h>
#include "ambient_selected_profile.h"
using namespace std;
static bool three_component=true;
static const char *VERSION="ATAC_LINKED_CK_V5_3C";
static const char *OPTIMIZER_VERSION="ATAC_PROFILE_BFGS_V2";
static const char *FIXED_PROFILE_VERSION="ATAC_LINKED_CK_FIXED_PROFILE_V5_3C";
static const char *mode(){return three_component?"three-component":"two-component";}
static void need(bool ok,const string& s) {
  if(!ok)throw runtime_error(s);
}
static void need(bool ok,const char* s) {
  if(!ok)throw runtime_error(s);
}
static vector<string> split(const string&s,char sep='\t') {
  vector<string> a;
  istringstream in(s);
  string x;
  while(getline(in,x,sep))a.push_back(x);
  return a;
}
static string file_id(const string& p) {
  struct stat s;
  need(stat(p.c_str(),&s)==0,"Missing input "+p);
  return p+":"+to_string(s.st_size)+":"+to_string(s.st_mtim.tv_sec)+":"+to_string(s.st_mtim.tv_nsec);
}
static void publish(const string&a,const string&b) {
  need(rename(a.c_str(),b.c_str())==0,"Cannot publish "+b);
}
static vector<string> lines(const string&p) {
  ifstream f(p);
  need(bool(f),"Cannot open "+p);
  vector<string> x;
  string s;
  while(getline(f,s))if(!s.empty())x.push_back(s);
  return x;
}
struct SourceMask {
  vector<int> allowed;
  set<int> excluded;
  double retained_mass=0;
};
struct Candidate {
  string id,identity;
  vector<int> donors;
  const SourceMask *source=nullptr;
  size_t equivalent=0;
  bool current=false, valid=true, decision_eligible=true, reversed=false;
  bool pair() const {return valid && donors.size()==2 && donors.front()!=donors.back();}
};
struct Cell {
  string barcode;
  vector<Candidate> candidates;
  vector<int> projected_donors, donor_column;
};
struct Fit {
  double r=1,rlo=0,rhi=1,min_c=0;
  string r_status="NO_CALLABLE_FRAGMENTS";
  double rho=0,ll=0,lo=0,hi=1,z=1,alpha=numeric_limits<double>::quiet_NaN(),orth=numeric_limits<double>::quiet_NaN();
  uint64_t n=0,sites=0,pair_fragments=0;
  string status="NO_CALLABLE_FRAGMENTS",exclusion="global_profile_no_exclusion";
  string rival_id="NA",rival_identity="NA",rival_status="UNAVAILABLE";
  double rival_delta=numeric_limits<double>::quiet_NaN();
  uint64_t rival_fragments=0;
  string competition_status="UNAVAILABLE";
  uint64_t competition_expected=0,competition_tested=0,competition_min_fragments=0;
  string winner_id="NA",winner_identity="NA",winner_status="UNAVAILABLE";
  uint64_t winner_fragments=0;
};
static bool same_dosage(const Candidate &a,const Candidate &b) {
  // Candidates have one or two sorted donor copies. A homotypic pair has
  // exactly the same genomic expectation as its single donor.
  return a.donors.front()==b.donors.front() && a.donors.back()==b.donors.back();
}
static double expectation(const double *q,const Candidate &candidate) {
  if(candidate.donors.size()==1)return q[candidate.donors[0]];
  return q[candidate.donors[0]]/2+q[candidate.donors[1]]/2;
}
struct CellRange {
  uint64_t start,end,sites;
  size_t cell;
};
struct Bucket {
  string path;
  uint64_t rows;
  vector<CellRange> cells;
};
struct Options {
  string samples,evidence,candidates,sources,out,selected_profile,selected_state,held_out;
  int threads=1,iterations=200,restarts=3;
  double tolerance=1e-7;
  uint64_t cell_bytes=256ULL*1024*1024;
};
// Each worker keeps only one mapped window of the immutable fragment bucket.
// Window boundaries are in whole fragment records, even for a wide donor panel.
class Mapping {
  int fd;
  size_t rows, stride, window_rows, page_size, first=0, last=0, mapped_bytes=0;
  unsigned char *mapping=nullptr, *records=nullptr;
public:
  static size_t window_bytes(uint64_t budget) {
    return min<uint64_t>(8ULL<<20,budget/8);
  }
  Mapping(const string &path,size_t rows_,size_t stride_,uint64_t budget)
    : fd(open(path.c_str(),O_RDONLY)), rows(rows_),stride(stride_) {
    need(fd>=0,"Cannot open "+path);
    struct stat status;
    if(fstat(fd,&status)!=0 || uint64_t(status.st_size)!=rows*stride) {
      close(fd);
      throw runtime_error("Truncated fragment bucket "+path);
    }
    page_size=static_cast<size_t>(getpagesize());
    const size_t window=max(page_size,window_bytes(budget));
    window_rows=max<size_t>(1,window/stride);
  }
  const unsigned char *row(size_t index) {
    if(index<first || index>=last) {
      if(mapping)munmap(mapping,mapped_bytes);
      mapping=nullptr;
      first=index/window_rows*window_rows;
      last=first+min(window_rows,rows-first);
      const size_t offset=first*stride, padding=offset%page_size;
      mapped_bytes=(last-first)*stride+padding;
      void *address=mmap(nullptr,mapped_bytes,PROT_READ,MAP_PRIVATE,fd,offset-padding);
      need(address!=MAP_FAILED,"Cannot map fragment input window");
      mapping=static_cast<unsigned char*>(address);
      records=mapping+padding;
    }
    return records+(index-first)*stride;
  }
  ~Mapping() {
    if(mapping)munmap(mapping,mapped_bytes);
    close(fd);
  }
};

// A column can be regenerated exactly from the immutable observations. Keep it
// whole if it fits, otherwise keep a block and refill it on a sequential pass.
// Both storage modes call the same block producer and the same optimizer.
template<bool Bounded> class FragmentColumn {
  typedef function<void(size_t,size_t,double*)> Producer;
  size_t count=0,width=1,block_rows=0;
  mutable size_t first=0,last=0;
  mutable vector<double> values;
  Producer produce;
public:
  template<class Fill> void reset(size_t rows,size_t columns,uint64_t slots,Fill fill) {
    count=rows;
    width=columns;
    block_rows=rows;
    if(Bounded && rows>slots/columns) {
      // Keep SIMD tiles intact across refills, even for a tiny requested
      // workspace. Only the last block has the scalar tail of the full input.
      const size_t available=min<uint64_t>(4096,slots/columns);
      block_rows=min(rows,max<size_t>(8,available-available%8));
    }
    // Grow to the requested size without retaining both generations or a
    // vector's geometric growth capacity.
    if(block_rows*width>values.capacity())vector<double>().swap(values);
    values.resize(block_rows*width);
    first=last=0;
    if(Bounded && block_rows<rows)produce=fill;
    else {
      produce=Producer();
      fill(0,rows,values.data());
      last=rows;
    }
  }
  const double *row(size_t index) const {
    if(Bounded && (index<first || index>=last)) {
      first=index/block_rows*block_rows;
      last=first+min(block_rows,count-first);
      produce(first,last,values.data());
    }
    return values.data()+(index-(Bounded?first:0))*width;
  }
  double operator[](size_t index) const {return row(index)[0];}
  size_t size() const {return count;}
  size_t block_end() const {return last;}
};

static bool dense_cell_fits(size_t fragments,size_t donors,uint64_t budget) {
  return fragments<=(budget-Mapping::window_bytes(budget))/sizeof(double)/(donors+12);
}

// Fragment log likelihoods recur across donors and fragments. Cache exact exp
// results in a small fixed table; collisions only cause recomputation.
class LikelihoodCache {
  struct Entry {uint32_t bits=0x7f800000;double value=0;};
  array<Entry,4096> entries;
public:
  double operator()(float x) {
    uint32_t bits;
    memcpy(&bits,&x,sizeof(bits));
    Entry &entry=entries[(bits*2654435761U)>>20];
    if(entry.bits!=bits) {
      entry.bits=bits;
      entry.value=max(1e-300,exp(double(x)));
    }
    return entry.value;
  }
};
static vector<double> simplex(vector<double> x,const vector<int>&active) {
  vector<double> v;
  double offset=-numeric_limits<double>::infinity();
  for(int d:active)offset=max(offset,x[d]);
  for(int d:active)x[d]-=offset;
  for(int d:active)v.push_back(x[d]);
  sort(v.begin(),v.end(),greater<double>());
  double sum=0,theta=0;
  int k=0;
  for(size_t i=0;i<v.size();++i) {
    sum+=v[i];
    double t=(sum-1)/(i+1);
    if(v[i]>t) {
      theta=t;
      k=i+1;
    }
  }
  need(k>0,"Invalid simplex");
  vector<double> out(x.size(),0);
  for(int d:active)out[d]=max(0.0,x[d]-theta);
  return out;
}
static bool distinguishing_fragment(double h,double other) {
  // Full-panel normalization can leave every considered candidate likelihood
  // tiny. Count their relative separation, preserving the same tolerance,
  // rather than treating a shared multiplicative factor as lost evidence.
  const double scale=max(h,other);
  return scale>0 && abs(h/scale-other/scale)>1e-8;
}
// Pass contiguous scalar pairs to the same numerical kernel in both modes.
// Keep accumulators across block boundaries to retain fragment addition order.
template<bool Bounded,class Visit> static void each_pair_block(
    const FragmentColumn<Bounded> &h,const FragmentColumn<Bounded> &b,Visit visit) {
  for(size_t i=0;i<h.size();) {
    const double *bg=b.row(i), *fg=h.row(i);
    const size_t next=min(h.block_end(),b.block_end());
    visit(fg,bg,next-i);
    i=next;
  }
}

static inline double grouped_mixture(double r,double h,double b) {
  // The dense kernel rounds the background product, then combines the
  // foreground product using the compiler's multiply-add contraction policy.
  volatile double background=r*b;
  return (1-r)*h+background;
}
template<bool Bounded> static Fit fraction(const FragmentColumn<Bounded>&h,const FragmentColumn<Bounded>&b,
        bool intervals,uint64_t run_slots,double *background_ll=nullptr) {
  Fit f;
  f.n=h.size();
  if(!h.size())return f;
  double maxdiff=0;
  for(size_t i=0;i<h.size();++i) {
    double scale=max(h[i],b[i]);
    if(scale>0)maxdiff=max(maxdiff,abs(h[i]/scale-b[i]/scale));
    if(maxdiff>=1e-12)break;
  }
  // Sorted fragment vectors often repeat. Reuse only their scalar terms;
  // additions still follow the original fragment order, never count * term.
  vector<size_t> runs;
  bool grouped=false;
  if(h.size()>=128) {
    size_t repeated=0;
    for(size_t i=1;i<64;++i)if(h[i]==h[i-1]&&b[i]==b[i-1])++repeated;
    if(repeated>=8) {
      grouped=true;
      // When a dense run index would exceed its share of the budget,
      // discover each run as it is consumed without changing the additions.
      if(!Bounded || h.size()<=run_slots) {
        runs.reserve(h.size());
        for(size_t i=1;i<h.size();++i)if(h[i]!=h[i-1]||b[i]!=b[i-1])runs.push_back(i);
        runs.push_back(h.size());
      }
    }
  }
  auto run_end=[&](size_t begin,size_t ordinal) {
    if(!runs.empty())return runs[ordinal];
    const double foreground=h[begin],background=b[begin];
    size_t end=begin+1;
    while(end<h.size() && h[end]==foreground && b[end]==background)++end;
    return end;
  };
  auto ll=[&](double r) {
    if(r==1&&background_ll&&!isnan(*background_ll))return *background_ll;
    double x=0;
    if(!grouped) {
      each_pair_block(h,b,[&](const double *fg,const double *bg,size_t n){
        for(size_t i=0;i<n;++i)x+=log(max(1e-300,(1-r)*fg[i]+r*bg[i]));
      });
    } else {
      size_t begin=0;
      for(size_t ordinal=0;begin<h.size();++ordinal) {
        const size_t end=run_end(begin,ordinal);
        const double term=log(max(1e-300,grouped_mixture(r,h[begin],b[begin])));
        for(;begin<end;++begin)x+=term;
      }
    }
    if(r==1&&background_ll)*background_ll=x;
    return x;
  };
  auto score=[&](double r) {
    double x=0;
    if(!grouped) {
      each_pair_block(h,b,[&](const double *fg,const double *bg,size_t n){
        for(size_t i=0;i<n;++i)x+=(bg[i]-fg[i])/max(1e-300,(1-r)*fg[i]+r*bg[i]);
      });
    } else {
      size_t begin=0;
      for(size_t ordinal=0;begin<h.size();++ordinal) {
        const size_t end=run_end(begin,ordinal);
        const double term=(b[begin]-h[begin])/max(1e-300,grouped_mixture(r,h[begin],b[begin]));
        for(;begin<end;++begin)x+=term;
      }
    }
    return x;
  };
  if(maxdiff<1e-12) {
    f.ll=ll(0);
    f.status="UNIDENTIFIABLE";
    return f;
  }
  if(score(0)<=0)f.rho=0;
  else if(score(1)>=0)f.rho=1;
  else {
    double lo=0,hi=1,r=.1;
    for(int i=0;i<50;++i) {
      double g=0,hess=0;
      if(!grouped) {
        each_pair_block(h,b,[&](const double *fg,const double *bg,size_t n){
          for(size_t j=0;j<n;++j) {
            double v=(bg[j]-fg[j])/max(1e-300,(1-r)*fg[j]+r*bg[j]);
            g+=v;
            hess-=v*v;
          }
        });
      } else {
        size_t begin=0;
        for(size_t ordinal=0;begin<h.size();++ordinal) {
          const size_t end=run_end(begin,ordinal);
          // Keep the per-fragment multiply/subtract expression, including
          // the compiler's FMA policy, when a ratio is reused.
          volatile double v=(b[begin]-h[begin])/max(1e-300,grouped_mixture(r,h[begin],b[begin]));
          for(;begin<end;++begin){g+=v;hess-=v*v;}
        }
      }
      if(g>0)lo=r;
      else hi=r;
      double n=r-g/hess;
      if(!isfinite(n)||n<=lo||n>=hi)n=(lo+hi)/2;
      r=n;
      if(hi-lo<1e-9)break;
    }
    f.rho=r;
  }
  f.ll=ll(f.rho);
  f.status=f.rho==1?"UPPER_BOUNDARY":"PASS";
  if(intervals) {
    double cutoff=f.ll-1.920729410347062;
    const bool need_lower=(f.rho==0?f.ll:ll(0))<cutoff;
    const bool need_upper=(f.rho==1?f.ll:ll(1))<cutoff;
    if(need_lower && need_upper) {
      double llo=0, lhi=f.rho, ulo=f.rho, uhi=1;
      for(int step=0;step<45;++step) {
        const double lower=(llo+lhi)/2, upper=(ulo+uhi)/2;
        double lvalue=0, uvalue=0;
        if(!grouped) {
          each_pair_block(h,b,[&](const double *fg,const double *bg,size_t n){
            for(size_t j=0;j<n;++j) {
              lvalue+=log(max(1e-300,(1-lower)*fg[j]+lower*bg[j]));
              uvalue+=log(max(1e-300,(1-upper)*fg[j]+upper*bg[j]));
            }
          });
        } else {
          size_t begin=0;
          for(size_t ordinal=0;begin<h.size();++ordinal) {
            const size_t end=run_end(begin,ordinal);
            const double lt=log(max(1e-300,grouped_mixture(lower,h[begin],b[begin])));
            const double ut=log(max(1e-300,grouped_mixture(upper,h[begin],b[begin])));
            for(;begin<end;++begin) { lvalue+=lt; uvalue+=ut; }
          }
        }
        if(lvalue>cutoff)lhi=lower; else llo=lower;
        if(uvalue>cutoff)ulo=upper; else uhi=upper;
      }
      f.lo=(llo+lhi)/2;
      f.hi=(ulo+uhi)/2;
    }
    else if(need_lower) {
      double lo=0,hi=f.rho;
      for(int i=0;i<45;++i) {
        double m=(lo+hi)/2;
        if(ll(m)>cutoff)hi=m;
        else lo=m;
      }
      f.lo=(lo+hi)/2;
    }
    else if(need_upper) {
      double lo=f.rho,hi=1;
      for(int i=0;i<45;++i) {
        double m=(lo+hi)/2;
        if(ll(m)>cutoff)lo=m;
        else hi=m;
      }
      f.hi=(lo+hi)/2;
    }
    if(f.hi-f.lo>=.8)f.status="WEAKLY_IDENTIFIED";
  }
  return f;
}

// The cell likelihood is concave in ((1-c)*r, (1-c)*(1-r), c). At fixed c
// the feasible slice is a line. Its maximized likelihood is concave in c.
// At fixed r the slice is also a line, giving both likelihood profiles.
template<bool Bounded> class LinkedPair {
  typedef FragmentColumn<Bounded> Column;
  const Column &a, &d, &b;
  const size_t n;
  struct Point {
    double c=0,r=0,g=0,info=0,gc=0,gr=0,cc=0,cross=0;
  };
  template<class Use> void each(Use use) const {
    for(size_t i=0;i<n;) {
      const double *x=a.row(i),*y=d.row(i),*z=b.row(i);
      size_t end=min(a.block_end(),min(d.block_end(),b.block_end()));
      for(size_t k=0;k<end-i;++k)use(x[k],y[k],z[k]);
      i=end;
    }
  }
  double likelihood(double c,double r) const {
    double sum=0;
    each([&](double x,double y,double z) {
      sum+=log(max(1e-300,(1-c)*(r*x+(1-r)*y)+c*z));
    });
    need(isfinite(sum),"Nonfinite ATAC pair likelihood");
    return sum;
  }
  // Newton accelerates a derivative-sign bracket, with bisection for
  // extreme curvature. Require a 1e-13 bracket or a stationary root.
  Point line(bool fixed_c,double fixed,double initial) const {
    auto evaluate=[&](double t) {
      Point p;
      p.c=fixed_c?fixed:t; p.r=fixed_c?t:fixed;
      each([&](double x,double y,double z){
        double h=p.r*x+(1-p.r)*y;
        double inv=1./max(1e-300,(1-p.c)*h+p.c*z);
        double dc=(z-h)*inv, slope=fixed_c?(1-p.c)*(x-y)*inv:dc;
        p.g+=slope; p.info+=slope*slope;
        if(fixed_c){p.gc+=dc;p.cc+=dc*dc;p.cross+=slope*dc;}
        else p.gr+=(1-p.c)*(x-y)*inv;
      });
      return p;
    };
    Point p=evaluate(0);
    if(p.g<=0)return p;
    p=evaluate(1);
    if(p.g>=0)return p;
    double lo=0,hi=1,t=initial>0&&initial<1?initial:.5;
    for(int iter=0;iter<96;++iter){
      p=evaluate(t);
      if(p.g==0 || hi-lo<=1e-13)return p;
      if(p.g>0)lo=t;else hi=t;
      const double step=p.g/p.info;
      if(isfinite(p.info)&&abs(step)<1e-13&&abs(p.g)<1e-11*n)return p;
      const double next=t+step;
      t=(iter<36 && next>lo && next<hi)?next:(lo+hi)/2;
    }
    throw runtime_error("ATAC conditional fit did not converge");
  }
  Point optimum() const {
    Point p=line(true,0,.5);
    if(p.gc<=0)return p;
    // At c=1, use the larger of the two feasible gains toward the parents.
    double left=0,right=0;
    each([&](double x,double y,double z){left+=(x-z)/z;right+=(y-z)/z;});
    if(max(left,right)<=0){p.c=1;p.r=.5;return p;}
    double lo=0,hi=1,c=.1;
    for(int iter=0;iter<96;++iter){
      p=line(true,c,p.r);
      if(p.gc==0 || hi-lo<=1e-13)return p;
      if(p.gc>0)lo=c;else hi=c;
      // Schur complement after maximizing the endogenous split.
      double info=p.cc;
      if(p.r>0&&p.r<1&&p.info>0)info-=(p.cross/p.info)*p.cross;
      const double step=p.gc/info;
      if(info>0&&isfinite(info)&&abs(step)<1e-13&&abs(p.gc)<1e-11*n)return p;
      const double next=c+step;
      c=(iter<36 && info>0 && next>lo && next<hi)?next:(lo+hi)/2;
    }
    throw runtime_error("ATAC joint fit did not converge");
  }
  // If background = donor2 + lambda*(donor1-donor2), all predictions
  // depend only on t=(1-c)*r+lambda*c. Intersect that exact line with
  // the simplex. Rank one does not imply a nonunique extremal vertex.
  bool collinear(double &lambda) const {
    double span=0;
    each([&](double x,double y,double z){
      const double delta=abs(x-y)/max(x,y);
      if(delta>span){span=delta;lambda=(z-y)/(x-y);}
    });
    if(!span)return false;
    bool flat=true;
    each([&](double x,double y,double z){
      if(abs((z-y)-lambda*(x-y))>1e-12*max(z,max(x,y)))flat=false;
    });
    return flat;
  }
  // Keep the largest ambient mass among tied solutions. It gives the
  // maximum directional derivative whenever that derivative is positive.
  void ridge(Fit& f,double lambda) const {
    double low=0;
    if(lambda>1 || lambda<0) {
      f.r=lambda>1?0:1;
      f.rho=line(false,f.r,.1).c;
      double distance=lambda>1?lambda:1-lambda;
      low=max(0.,(distance*f.rho-1)/(distance-1));
      if(f.rho==1)low=1;
    } else {
      const double t=line(true,0,.5).r;
      if(t==lambda){f.rho=1;f.r=.5;}
      else if(t<lambda){f.rho=t/lambda;f.r=0;}
      else {f.rho=(1-t)/(1-lambda);f.r=1;}
    }
    if(f.rho>low+64*numeric_limits<double>::epsilon()){
      f.min_c=low;
      f.status="UNIDENTIFIABLE";
      f.r_status="UNIDENTIFIABLE";
    }
  }
  // Project the conditional likelihood-ratio support onto both axes.
  // A fixed split traces a ray from the ambient vertex. The likelihood
  // superlevel set is convex, so projected support is a single interval.
  void limits(bool fixed_c,double center,double nuisance,double cutoff,double& low,double& high) const {
    auto end=[&](double edge){
      double inside=center,outside=edge;
      double t=edge;
      for(int iter=0;iter<60;++iter){
        Point p=line(fixed_c,t,nuisance);
        const double v=likelihood(p.c,p.r);
        if(v>=cutoff){
          if(iter==0)return edge;
          inside=t;
        } else outside=t;
        if(abs(v-cutoff)<1e-11 || abs(inside-outside)<1e-12)return t;
        nuisance=fixed_c?p.r:p.c;
        const double next=t+(cutoff-v)/(fixed_c?p.gc:p.gr);
        t=iter<18 && next>min(inside,outside)&&next<max(inside,outside)
           ?next:(inside+outside)/2;
      }
      return t;
    };
    low=end(0);high=end(1);
  }
public:
  LinkedPair(const Column& first,const Column& second,const Column& ambient):
      a(first),d(second),b(ambient),n(first.size()) {}
  Fit fit(bool intervals,uint64_t slots) const {
    Fit f;f.n=n;
    if(!n)return f;
    bool equal=true;
    for(size_t j=0;j<n&&equal;++j)equal=abs(a[j]-d[j])<=1e-12*max(a[j],d[j]);
    if(equal){
      f=fraction(a,b,intervals,slots);
      f.r=.5;
      f.r_status=f.rho==1?"ALL_AMBIENT":"UNIDENTIFIABLE";
      if(f.status=="UNIDENTIFIABLE")f.rho=1;
      f.ll=likelihood(f.rho,f.r);
      return f;
    }
    f.status=f.r_status="PASS";
    double lambda=0;
    if(collinear(lambda))ridge(f,lambda);
    else {
      Point point=optimum();
      f.r=point.r;f.rho=point.c;
      // Match constituent scores exactly on the same receiver background.
      if(f.rho<1 && (f.r==0 || f.r==1))
        f.rho=fraction(f.r==1?a:d,b,false,slots).rho;
    }
    f.ll=likelihood(f.rho,f.r);
    if(f.status=="UNIDENTIFIABLE")return f;
    if(f.rho==1){f.status="UPPER_BOUNDARY";f.r_status="ALL_AMBIENT";}
    if(intervals){
      const double cutoff=f.ll-1.920729410347062;
      limits(true,f.rho,f.r,cutoff,f.lo,f.hi);
      if(f.hi-f.lo>=.8)f.status="WEAKLY_IDENTIFIED";
      if(f.rho<1){
        limits(false,f.r,f.rho,cutoff,f.rlo,f.rhi);
        if(f.rhi-f.rlo>=.8)f.r_status="WEAKLY_IDENTIFIED";
      }
    }
    return f;
  }
};

template<bool Bounded> static Fit fit_candidate(
    const FragmentColumn<Bounded>&first,const FragmentColumn<Bounded>&second,
    const FragmentColumn<Bounded>&background,bool distinct,bool intervals,
    uint64_t slots,double *background_ll) {
  if(distinct && three_component)
    return LinkedPair<Bounded>(first,second,background).fit(intervals,slots);
  // first is the canonical equal-contribution column for legacy pairs.
  Fit fit=fraction(first,background,intervals,slots,background_ll);
  if(three_component && fit.status=="UNIDENTIFIABLE"){
    fit.rho=1;
    fit.ll=0;
    for(size_t j=0;j<fit.n;++j)fit.ll+=log(background[j]);
  }
  fit.r=distinct?.5:1;
  fit.r_status=!distinct?"NOT_APPLICABLE":fit.rho==1?"ALL_AMBIENT":"FIXED_50_50";
  return fit;
}



// Internal columns follow sorted panel order. Publish the order in the
// input genotype, including the complement of both interval endpoints.
static double reported_r(const Candidate& candidate,const Fit& f){
  return candidate.reversed?1-f.r:f.r;
}
static bool measurable_r(const Fit& f){
  return f.r_status=="PASS" || f.r_status=="WEAKLY_IDENTIFIED";
}
static const char *fit_fields=
  "\tparent1\tparent2\tcontamination_status\tparental_fraction_status"
  "\tparental_ci_low\tparental_ci_high\teffective_identity\tscoring_c\tscoring_r"
  "\tmodel_mode\tfit_method_version\tinterval_method";
static void put_value(ostream& out,bool valid,double value){
  if(valid)out<<value;else out<<"NA";
}
static void put_balance(ostream& out,const Candidate& ca,const Fit& f,bool valid){
  put_value(out,valid && (measurable_r(f)||f.r_status=="FIXED_50_50"),reported_r(ca,f));
}
static void put_details(ostream& out,const Candidate& ca,const Fit& f,const string& failure){
  auto names=split(ca.identity,'+');
  string parent1=names.empty()?"NA":names.front(),parent2=names.size()==2?names.back():"NA";
  const bool valid=f.n&&failure.empty();
  const string status=!failure.empty()?failure:f.status;
  const double r=reported_r(ca,f);
  string effective="UNAVAILABLE";
  if(valid){
    if(f.status=="UNIDENTIFIABLE")effective="UNIDENTIFIABLE";
    else if(f.rho==1)effective="ALL_AMBIENT";
    else if(!ca.pair())effective=parent1;
    else if(f.r_status=="UNIDENTIFIABLE")effective="PARENTS_UNIDENTIFIABLE";
    else effective=r==1?parent1:r==0?parent2:ca.identity;
  }
  out<<'\t'<<parent1<<'\t'<<parent2<<'\t'<<status<<'\t'<<(valid?f.r_status:status)<<'\t';
  put_value(out,valid&&measurable_r(f),ca.reversed?1-f.rhi:f.rlo);
  out<<'\t';
  put_value(out,valid&&measurable_r(f),ca.reversed?1-f.rlo:f.rhi);
  out<<'\t'<<effective<<'\t';
  // scoring_c and scoring_r are for prediction only, including a
  // deterministic representative when a public estimate is unavailable.
  put_value(out,valid,f.rho);out<<'\t';put_value(out,valid,r);
  out<<'\t'<<mode()<<'\t'<<OPTIMIZER_VERSION<<'\t'
     <<(valid&&f.status!="UNIDENTIFIABLE"?"CONDITIONAL_PROFILE_LR95_FIXED_CANDIDATE_BACKGROUND":"NA");
}


struct Evaluation {
  double ll=0;
  uint64_t n=0;
  vector<double> gradient,bonus;
  vector<size_t> branch;
  vector<vector<Fit>> fits;
  vector<string>receivers;
};
class Model {
  public:Options o;
  vector<string> samples;
  vector<int> active;
  vector<Cell> cells;
  map<string,size_t> cell_index;
  vector<Bucket>buckets;
  map<pair<int,int>,SourceMask> source_masks;
  size_t stride;
  uint64_t evaluations=0,line_search_rejections=0;
  double evaluation_seconds=0,preparation_seconds=0;
  void prepare() {
    const auto begun=chrono::steady_clock::now();
    for(Cell &cell:cells) {
      // Input validation below still covers the complete donor panel. Only
      // these donors enter a mixture, genotype, geometry, or gradient for
      // this cell; keep their original order in the compact likelihood matrix.
      cell.projected_donors.clear();
      cell.donor_column.assign(samples.size(), -1);
      for(int d:active)cell.donor_column[d]=0;
      for(const Candidate &candidate:cell.candidates)
        for(int d:candidate.donors)cell.donor_column[d]=0;
      for(size_t d=0;d<samples.size();++d)if(cell.donor_column[d]>=0){
        cell.donor_column[d]=static_cast<int>(cell.projected_donors.size());
        cell.projected_donors.push_back(static_cast<int>(d));
      }
      map<pair<int,int>,size_t> equivalents;
      for(size_t c=0;c<cell.candidates.size();++c) {
        Candidate &candidate=cell.candidates[c];
        const auto key=make_pair(candidate.donors.front(),candidate.donors.back());
        auto entry=source_masks.emplace(key,SourceMask());
        SourceMask &mask=entry.first->second;
        if(entry.second) {
          mask.excluded.insert(candidate.donors.begin(),candidate.donors.end());
          for(int d:active)if(!mask.excluded.count(d))mask.allowed.push_back(d);
        }
        candidate.source=&mask;
        candidate.equivalent=equivalents.emplace(key,c).first->second;
      }
    }
    vector<string> errors(buckets.size());
    vector<size_t> blocked_cells(buckets.size(),0);
#pragma omp parallel for num_threads(o.threads) schedule(dynamic,1)
    for(size_t bi=0;bi<buckets.size();++bi)try {
      Bucket &bucket=buckets[bi];
      Mapping data(bucket.path,bucket.rows,stride,o.cell_bytes);
      string previous;
      for(uint64_t start=0;start<bucket.rows;) {
        const unsigned char *record=data.row(start);
        string cb((const char*)record,16);
        need(previous.empty()||previous<cb,"Fragment bucket must be barcode-sorted");
        previous=cb;
        uint64_t end=start+1,sites=0;
        while(end<bucket.rows&&memcmp(cb.data(),data.row(end),16)==0)++end;
        const auto ci=cell_index.find(cb);
        need(ci!=cell_index.end(),"Evidence outside called-cell candidate roster: "+cb);
        for(uint64_t f=start;f<end;++f) {
          const unsigned char *row=data.row(f);
          uint32_t sn;
          memcpy(&sn,row+16,4);
          sites+=sn;
          for(size_t d=0;d<samples.size();++d) {
            float x;
            memcpy(&x,row+20+4*d,4);
            need(isfinite(x)&&x<=1e-4,"Invalid donor likelihood in fragment cache");
          }
        }
        bucket.cells.push_back({start,end,sites,ci->second});
        if(!dense_cell_fits(end-start,samples.size(),o.cell_bytes))++blocked_cells[bi];
        start=end;
      }
    }catch(const exception &e){errors[bi]=e.what();}
    for(const string &error:errors)need(error.empty(),error);
    cerr<<"Profile training: bounded_cells="<<accumulate(blocked_cells.begin(),blocked_cells.end(),size_t(0))<<'\n';
    cell_index.clear();
    preparation_seconds=chrono::duration<double>(chrono::steady_clock::now()-begun).count();
  }
  template<bool Bounded> struct Workspace {
    FragmentColumn<Bounded> q,global_bg,h,b,second,bestb;
  };

  template<bool Bounded> void evaluate_cell(Workspace<Bounded> &workspace,Mapping &data,
      LikelihoodCache &likelihood,const vector<double>&w,int sx,bool details,const CellRange &range,
      Evaluation &out,double &bucket_ll,uint64_t &bucket_n,vector<double> &gradient,vector<double>& bonus) const {
    const Cell&cell=cells[range.cell];
    const size_t n=range.end-range.start;
    const uint64_t sites=range.sites;
    const size_t width=cell.projected_donors.size();
    const auto &column=cell.donor_column;
    // Split the workspace between the donor matrix, six scalar columns and
    // the run index after reserving the input window. One SIMD tile is indivisible.
    const uint64_t slots=(o.cell_bytes-Mapping::window_bytes(o.cell_bytes))/sizeof(double)/8;
    auto &q=workspace.q, &global_bg=workspace.global_bg, &h=workspace.h, &b=workspace.b;
    auto &second=workspace.second, &bestb=workspace.bestb;
    q.reset(n,width,slots,[&](size_t first,size_t last,double *dest) {
      for(size_t f=first;f<last;++f) {
        const unsigned char *record=data.row(range.start+f);
        for(int donor:cell.projected_donors) {
          float x;
          memcpy(&x,record+20+4*donor,sizeof(x));
          *dest++=likelihood(x);
        }
      }
    });
    const auto cell_expectation=[&](size_t f,const Candidate &candidate,double r) {
      const double *row=q.row(f);
      const double x=row[column[candidate.donors.front()]];
      if(!candidate.pair())return x;
      const double y=row[column[candidate.donors.back()]];
      return r*x+(1-r)*y;
    };
    const auto parental_columns=[&](const Candidate &candidate) {
      const Candidate *genotype=&candidate;
      h.reset(n,1,slots,[&,genotype](size_t first,size_t last,double *dest) {
        for(size_t f=first;f<last;++f)*dest++=cell_expectation(f,*genotype,three_component?1:.5);
      });
      if(three_component && candidate.pair())
        second.reset(n,1,slots,[&,genotype](size_t first,size_t last,double *dest) {
          for(size_t f=first;f<last;++f)*dest++=cell_expectation(f,*genotype,0);
        });
    };
    global_bg.reset(n,1,slots,[&](size_t first,size_t last,double *dest) {
      for(size_t f=first;f<last;++f) {
        const double *row=q.row(f);
        double bg=0;
        for(int d:active)bg+=w[d]*row[column[d]];
        *dest++=bg;
      }
    });
    double global_ll=numeric_limits<double>::quiet_NaN();
    vector<Fit> fits;
    fits.reserve(cell.candidates.size());
    size_t best=0;
    double bestll=-numeric_limits<double>::infinity();
    vector<int>bestallowed;
    double bestz=1;
    bool best_global=true;
    for(size_t c=0;c<cell.candidates.size();++c) {
      const auto&candidate=cell.candidates[c];
      if(candidate.equivalent!=c) {
        const Fit &reused=fits[candidate.equivalent];
        if(!(reused.ll>bestll+1e-10||(abs(reused.ll-bestll)<=1e-10&&candidate.current))) {
          fits.push_back(reused);
          continue;
        }
      }
      const vector<int> *allowed=&candidate.source->allowed;
      double z=sx?candidate.source->retained_mass:0;
      const bool excluded=sx&&z>1e-12;
      const char *exclusion=sx?"hard_source_exclusion":"global_profile_no_exclusion";
      if(!excluded) {
        allowed=&active;
        z=1;
        if(sx)exclusion="degenerate_all_mass_excluded_fallback_global";
      }
      parental_columns(candidate);
      if(excluded) {
        const SourceMask *mask=candidate.source;
        b.reset(n,1,slots,[&,mask,z](size_t first,size_t last,double *dest) {
          for(size_t f=first;f<last;++f) {
            // Resolve the global column before taking a pointer into the
            // donor window; refilling the former may move the latter.
            // Summing retained donors directly prevents cancellation if
            // excluded parents explain virtually all fragment likelihood.
            const bool direct=three_component||z<1e-4;
            double bg=direct?0:global_bg[f];
            const double *row=q.row(f);
            if(direct) {
              for(int d:mask->allowed)bg+=w[d]*row[column[d]]/z;
            } else {
              for(int d:mask->excluded)bg-=w[d]*row[column[d]];
              bg=max(1e-300,bg/z);
            }
            *dest++=bg;
          }
        });
      }
      Fit fit=candidate.equivalent==c?
          fit_candidate(h,second,excluded?b:global_bg,candidate.pair(),false,slots,excluded?nullptr:&global_ll)
          :fits[candidate.equivalent];
      if(details) {
        fit.z=z;
        fit.exclusion=exclusion;
        fit.sites=sites;
      }
      fits.push_back(fit);
      if(fit.ll>bestll+1e-10||(abs(fit.ll-bestll)<=1e-10&&candidate.current)) {
        bestll=fit.ll;
        best=c;
        best_global=!excluded;
        if(excluded)swap(bestb,b);
        bestallowed=*allowed;
        bestz=z;
      }
    }
    const auto &receiver_background=best_global?global_bg:bestb;
    const double fitted_c=fits.empty()?0:fits[best].rho;
    const double fitted_r=fits.empty()?1:fits[best].r;
    if(three_component&&!details&&!fits.empty()){
      out.branch[range.cell]=cell.candidates[best].equivalent;
      // At a tie the directional derivative is the maximum over active
      // branches, not the derivative of an arbitrary tie-break. For a
      // normalized profile g.w=0, hence g[d] is the gain toward vertex d.
      // Compute the extra possible gain only when the maximum is nonsmooth.
      bool tie=fits[best].status=="UNIDENTIFIABLE";
      for(size_t j=0;j<fits.size()&&!tie;++j)
        tie=cell.candidates[j].equivalent!=cell.candidates[best].equivalent &&
            abs(fits[j].ll-bestll)<=1e-10 && (fitted_c>0||fits[j].rho>0);
      if(tie){
        vector<double> chosen(w.size(),0),maximum(w.size(),-numeric_limits<double>::infinity());
        for(size_t j=0;j<fits.size();++j){
          const auto& ca=cell.candidates[j];
          if(ca.equivalent!=j || abs(fits[j].ll-bestll)>1e-10)continue;
          const auto& f=fits[j];
          bool masked=sx&&ca.source->retained_mass>1e-12;
          const auto& allowed=masked?ca.source->allowed:active;
          double z=masked?ca.source->retained_mass:1;
          vector<double> g(w.size(),0);
          if(f.rho>0)for(size_t k=0;k<n;++k){
            double h=cell_expectation(k,ca,f.r),bg=0;
            const double *row=q.row(k);
            for(int d:allowed)bg+=w[d]*row[column[d]]/z;
            double factor=f.rho/max(1e-300,(1-f.rho)*h+f.rho*bg)/z;
            for(int d:allowed)g[d]+=factor*(row[column[d]]-bg);
          }
          if(j==cell.candidates[best].equivalent)chosen=g;
          for(int d:active){
            if(f.status=="UNIDENTIFIABLE"&&g[d]<0)g[d]*=f.min_c/f.rho;
            maximum[d]=max(maximum[d],g[d]);
          }
        }
        for(int d:active)bonus[d]+=maximum[d]-chosen[d];
      }
    }
    if(details&&!fits.empty()) {
      Fit &selected_fit=fits[best];
      const Candidate &candidate=cell.candidates[best];
      // This geometry is on the complete fragment likelihood vector, not RNA
      // genotype-bin expectations. Its gate is explicitly versioned by the adapter.
      if(candidate.donors.size()==2) {
        int a=candidate.donors[0],d=candidate.donors[1];
        // Donor identities are unordered. The gate points toward the
        // parent contributing more source mass, never a panel index.
        // This changes only the separately versioned ATAC geometry.
        if(w[d]>w[a])swap(a,d);
        double num=0,den=0;
        each_pair_block(q,global_bg,[&](const double *donors,const double *bg,size_t count){
          for(size_t f=0;f<count;++f) {
            double axis=donors[f*width+column[a]]-donors[f*width+column[d]];
            num+=(bg[f]-donors[f*width+column[d]])*axis;
            den+=axis*axis;
          }
        });
        if(den>1e-14) {
          selected_fit.alpha=num/den;
          double v=0;
          each_pair_block(q,global_bg,[&](const double *donors,const double *bg,size_t count){
            for(size_t f=0;f<count;++f) {
              double residual=bg[f]-donors[f*width+column[d]]-
                  selected_fit.alpha*(donors[f*width+column[a]]-donors[f*width+column[d]]);
              v+=residual*residual;
            }
          });
          selected_fit.orth=sqrt(v/n);
        }
      }
      // Controlled candidate comparisons hold the selected endpoint's receiver
      // profile fixed. Candidate-dependent source-exclusion fits above select the
      // native receiver; they are not silently called a shared-profile contrast.
      out.receivers[range.cell]=cell.candidates[best].identity;
      const Fit receiver=fits[best];
      bool have_current=false;
      size_t current=cell.candidates.size();
      for(size_t c=0;c<cell.candidates.size();++c)if(cell.candidates[c].current) {
        have_current=true;
        current=c;
        break;
      }
      double receiver_ll=numeric_limits<double>::quiet_NaN();
      for(size_t c=0;c<cell.candidates.size();++c) {
        if(cell.candidates[c].equivalent!=c) {
          fits[c]=fits[cell.candidates[c].equivalent];
          continue;
        }
        const auto &hypothesis=cell.candidates[c];
        parental_columns(hypothesis);
        Fit controlled=fit_candidate(h,second,receiver_background,hypothesis.pair(),true,slots,&receiver_ll);
        controlled.z=receiver.z;
        controlled.exclusion=receiver.exclusion;
        controlled.sites=sites;
        controlled.alpha=receiver.alpha;
        controlled.orth=receiver.orth;
        fits[c]=controlled;
      }
      if(have_current)for(size_t c=0;c<cell.candidates.size();++c)
        for(size_t f=0;f<n;++f)
          if(distinguishing_fragment(cell_expectation(f,cell.candidates[c],fits[c].r),
                                     cell_expectation(f,cell.candidates[current],fits[current].r)))
            ++fits[c].pair_fragments;
      vector<size_t> order;
      for(size_t c=0;c<cell.candidates.size();++c)
        if(cell.candidates[c].decision_eligible)order.push_back(c);
      stable_sort(order.begin(),order.end(),[&](size_t a,size_t b) {
        if(fits[a].ll!=fits[b].ll)return fits[a].ll>fits[b].ll;
        return cell.candidates[a].id<cell.candidates[b].id;
      });
      if(!order.empty()) {
        const size_t top=order.front();
        const bool current_top=have_current&&same_dosage(cell.candidates[current],cell.candidates[top]);
        for(size_t c=0;c<cell.candidates.size();++c) {
          Fit &fit=fits[c];
          fit.winner_id=cell.candidates[top].id;
          fit.winner_identity=cell.candidates[top].identity;
          fit.winner_status="COMPLETE";
          if(current_top)fit.winner_fragments=fit.pair_fragments;
          else if(cell.candidates[c].equivalent!=c)fit.winner_fragments=fits[cell.candidates[c].equivalent].winner_fragments;
          else if(!same_dosage(cell.candidates[top],cell.candidates[c]))for(size_t f=0;f<n;++f) {
            const double h=cell_expectation(f,cell.candidates[top],fits[top].r);
            const double other=cell_expectation(f,cell.candidates[c],fits[c].r);
            if(distinguishing_fragment(h,other))++fit.winner_fragments;
          }
        }
      }
      // Reuse the loaded linked vectors. Only one nearest rival is
      // counted per candidate, O(candidates * fragments), not all pairs.
      for(size_t c=0;c<cell.candidates.size();++c) {
        Fit &fit=fits[c];
        if(!cell.candidates[c].decision_eligible){fit.rival_status="NOT_ELIGIBLE";continue;}
        fit.rival_status="NOT_APPLICABLE";
        for(size_t rival:order) {
          if(same_dosage(cell.candidates[c],cell.candidates[rival]))continue;
          fit.rival_id=cell.candidates[rival].id;
          fit.rival_identity=cell.candidates[rival].identity;
          fit.rival_status="COMPLETE";
          fit.rival_delta=fit.ll-fits[rival].ll;
          for(size_t other:order) {
            if(abs(fits[other].ll-fits[rival].ll)>1e-9)continue;
            if(!same_dosage(cell.candidates[c],cell.candidates[other]) &&
               !same_dosage(cell.candidates[rival],cell.candidates[other])) {
              // Do not pick the more distinguishable of tied rivals
              // merely because its hypothesis sorts first.
              fit.rival_status="AMBIGUOUS_NEAREST_RIVALS";
              break;
            }
          }
          // The nearest non-equivalent rival is the top class, or
          // this candidate is in the top class. Reuse that same pair.
          fit.rival_fragments=same_dosage(cell.candidates[c],cell.candidates[order.front()])?
              fits[rival].winner_fragments:fit.winner_fragments;
          break;
        }
      }
      vector<size_t> classes;
      vector<unsigned char> represented(cell.candidates.size(),0);
      for(size_t candidate:order) {
        const size_t equivalent=cell.candidates[candidate].equivalent;
        if(!represented[equivalent]){classes.push_back(candidate);represented[equivalent]=1;}
      }
      if(!classes.empty()) {
        const size_t top=classes.front();
        const bool tied=classes.size()>1 && abs(fits[top].ll-fits[classes[1]].ll)<=1e-9;
        // Preserve each actual top-versus-this-candidate contrast, even
        // when another candidate ties the top. The deterministic
        // representative is diagnostic; a tied class cannot establish
        // a unique identity through the full-competition status.
        uint64_t minimum=n,tested=0;
        if(!tied)for(size_t rival:classes) {
          if(rival==top)continue;
          minimum=min(minimum,fits[rival].winner_fragments);++tested;
        }
        for(size_t candidate:order) {
          Fit &fit=fits[candidate];
          fit.competition_expected=classes.size()-1;
          if(same_dosage(cell.candidates[top],cell.candidates[candidate]) ||
             (tied&&abs(fits[top].ll-fit.ll)<=1e-9)) {
            fit.competition_status=tied?"AMBIGUOUS_TOP":classes.size()==1?"NOT_APPLICABLE":"COMPLETE";
            fit.competition_tested=tested;
            fit.competition_min_fragments=tested?minimum:0;
          } else fit.competition_status="NOT_TOP";
        }
      }
    }
    if(!fits.empty()) {
      bucket_ll+=bestll;
      bucket_n+=n;
      // Use the winning native branch before the controlled comparisons.
      // Evaluate nonsmooth candidate switches with a new maximum on each
      // trial profile. The derivative here is for the active branch only.
      if(fitted_c>0) {
        for(size_t j=0;j<n;++j) {
          const double background=receiver_background[j];
          const double foreground=cell_expectation(j,cell.candidates[best],fitted_r);
          double factor=fitted_c/max(1e-300,(1-fitted_c)*foreground+fitted_c*background)/bestz;
          const double *row=q.row(j);
          for(int d:bestallowed)gradient[d]+=factor*(row[column[d]]-background);
        }
      }
    }
    if(details)out.fits[range.cell]=std::move(fits);
  }
  Evaluation evaluate(const vector<double>&w,int sx,bool details) {
    const auto begun=chrono::steady_clock::now();
    ++evaluations;
    if(sx)for(auto &entry:source_masks) {
      SourceMask &mask=entry.second;
      mask.retained_mass=0;
      for(int d:mask.allowed)mask.retained_mass+=w[d];
    }
    Evaluation out;
    out.gradient.assign(w.size(),0);
    out.bonus.assign(w.size(),0);
    if(!details&&three_component)out.branch.resize(cells.size());
    if(details) {
      out.fits.resize(cells.size());
      out.receivers.resize(cells.size());
    }
    vector<double>lls(buckets.size());
    vector<uint64_t>ns(buckets.size());
    vector<vector<double>>gs(buckets.size(),vector<double>(w.size(),0)),bs=gs;
    vector<string> errors(buckets.size());
#pragma omp parallel for num_threads(o.threads) schedule(dynamic,1)
    for(size_t bi=0;bi<buckets.size();++bi) {
      try {
        const auto&bk=buckets[bi];
        Mapping data(bk.path,bk.rows,stride,o.cell_bytes);
        LikelihoodCache likelihood;
        Workspace<false> dense;
        Workspace<true> blocked;
        bool using_dense=true;
        for(const CellRange &range:bk.cells) {
          const bool fits=dense_cell_fits(range.end-range.start,samples.size(),o.cell_bytes);
          if(fits!=using_dense) {
            if(using_dense)dense=Workspace<false>();
            else blocked=Workspace<true>();
            using_dense=fits;
          }
          if(fits)evaluate_cell(dense,data,likelihood,w,sx,details,range,out,lls[bi],ns[bi],gs[bi],bs[bi]);
          else evaluate_cell(blocked,data,likelihood,w,sx,details,range,out,lls[bi],ns[bi],gs[bi],bs[bi]);
        }
      }
      catch(const exception&e) {
        errors[bi]=e.what();
      }
    }
    for(size_t bi=0;bi<buckets.size();++bi) {
      need(errors[bi].empty(),errors[bi]);
      out.ll+=lls[bi];
      out.n+=ns[bi];
      for(size_t d=0;d<w.size();++d){out.gradient[d]+=gs[bi][d];out.bonus[d]+=bs[bi][d];}
    }
    if(out.n) {
      for(double&g:out.gradient)g/=out.n;
      for(double&g:out.bonus)g/=out.n;
    }
    evaluation_seconds+=chrono::duration<double>(chrono::steady_clock::now()-begun).count();
    return out;
  }
};
struct Endpoint {
  vector<double>w;
  bool converged=false;
  double ll=-numeric_limits<double>::infinity();
  int iteration=0;
};
// Damped BFGS on the source simplex; every trial uses the original likelihood.
static double dot(const vector<double>&a,const vector<double>&b) {
  double value=0;for(size_t i=0;i<a.size();++i)value+=a[i]*b[i];return value;
}
static vector<double> multiply(const vector<double>&a,const vector<double>&x) {
  vector<double>out(x.size(),0);
  for(size_t i=0;i<x.size();++i)for(size_t j=0;j<x.size();++j)out[i]+=a[i*x.size()+j]*x[j];
  return out;
}
static vector<double> identity_matrix(size_t n) {
  vector<double>a(n*n,0);for(size_t i=0;i<n;++i)a[i*n+i]=1;return a;
}
static bool cholesky(vector<double>&a,size_t n) {
  for(size_t i=0;i<n;++i)for(size_t j=0;j<=i;++j) {
    double x=a[i*n+j];for(size_t k=0;k<j;++k)x-=a[i*n+k]*a[j*n+k];
    if(i==j){if(!(x>1e-18)||!isfinite(x))return false;a[i*n+i]=sqrt(x);}
    else a[i*n+j]=x/a[j*n+j];
  }
  return true;
}
static vector<double> cholsolve(const vector<double>&a,vector<double>x) {
  const size_t n=x.size();
  for(size_t i=0;i<n;++i){for(size_t j=0;j<i;++j)x[i]-=a[i*n+j]*x[j];x[i]/=a[i*n+i];}
  for(size_t i=n;i-->0;){for(size_t j=i+1;j<n;++j)x[i]-=a[j*n+i]*x[j];x[i]/=a[i*n+i];}
  return x;
}
// Convex active-set QP: min g*d + d'B*d/2, sum(d)=0, w+d>=0.
static bool simplex_direction(const vector<double>&w,const vector<double>&g,
                              const vector<double>&B,vector<double>&d) {
  const size_t n=w.size();d.assign(n,0);vector<unsigned char>fixed(n,0);
  for(size_t i=0;i<n;++i)fixed[i]=w[i]<=0;
  for(size_t iteration=0;iteration<8*n*n+8;++iteration) {
    vector<size_t>free;for(size_t i=0;i<n;++i)if(!fixed[i])free.push_back(i);
    if(free.empty())return false;
    const size_t k=free.size();vector<double>A(k*k),rhs(k),ones(k,1),target=d;
    for(size_t i=0;i<k;++i) {
      rhs[i]=-g[free[i]];
      for(size_t j=0;j<n;++j)if(fixed[j])rhs[i]-=B[free[i]*n+j]*d[j];
      for(size_t j=0;j<k;++j)A[i*k+j]=B[free[i]*n+free[j]];
    }
    if(!cholesky(A,k))return false;
    auto z=cholsolve(A,rhs),v=cholsolve(A,ones);
    double sum_fixed=0;for(size_t j=0;j<n;++j)if(fixed[j])sum_fixed+=d[j];
    const double lambda=(accumulate(z.begin(),z.end(),0.0)+sum_fixed)/accumulate(v.begin(),v.end(),0.0);
    double alpha=1;size_t blocker=n;
    for(size_t i=0;i<k;++i) {
      const size_t j=free[i];target[j]=z[i]-lambda*v[i];
      if(target[j]<-w[j] && target[j]<d[j]) {
        double limit=max(0.0,(w[j]+d[j])/(d[j]-target[j]));
        if(limit<alpha){alpha=limit;blocker=j;}
      }
    }
    if(blocker<n) {
      for(size_t j=0;j<n;++j)d[j]+=alpha*(target[j]-d[j]);
      d[blocker]=-w[blocker];fixed[blocker]=1;continue;
    }
    d=std::move(target);const auto Bd=multiply(B,d);
    double worst=-1e-10;size_t release=n;
    for(size_t j=0;j<n;++j)if(fixed[j]) {
      const double multiplier=g[j]+Bd[j]+lambda;
      if(multiplier<worst){worst=multiplier;release=j;}
    }
    if(release==n)return true;
    fixed[release]=0;
  }
  return false;
}
static double projected_residual(const vector<double>&w,const vector<double>&g,const vector<int>&active) {
  vector<double>x=w;double offset=-numeric_limits<double>::infinity();
  for(int d:active){need(isfinite(g[d]),"Nonfinite ambient profile gradient");offset=max(offset,g[d]);}
  // Center before adding weights: a huge common gradient must not erase w.
  for(int d:active)x[d]+=g[d]-offset;
  const auto p=simplex(x,active);double residual=0;
  for(int d:active)residual=max(residual,abs(p[d]-w[d]));
  return residual;
}
static Endpoint train(Model&m,int sx,int restart,const string&contract) {
  const string signature=contract+"|optimizer="+OPTIMIZER_VERSION;const size_t n=m.active.size();
  Endpoint e;e.w.assign(m.samples.size(),0);double sum=0;
  for(int d:m.active){double v=restart==0?1.0:1.0+.5*sin((d+1)*(restart+1)*2.399963229728653);e.w[d]=v;sum+=v;}
  for(double&v:e.w)v/=sum;
  vector<double>B=identity_matrix(n);
  const string checkpoint=m.o.out+".SX"+to_string(sx)+".start"+to_string(restart)+".state";
  {
    ifstream old(checkpoint);string sig;getline(old,sig);
    if(old&&(sig==signature||sig==contract)) {
      old>>e.iteration>>e.converged>>e.ll;for(double&v:e.w)old>>v;
      need(bool(old),"Malformed model checkpoint "+checkpoint);
      if(sig==signature) {
        for(double&v:B)old>>v;
        need(bool(old),"Malformed optimizer checkpoint "+checkpoint);
        for(double v:B)need(isfinite(v),"Nonfinite optimizer checkpoint curvature");
        cerr<<"REUSE "<<checkpoint<<" iteration="<<e.iteration<<'\n';
      } else {
        e.iteration=0;e.converged=false;
        cerr<<"WARM_START "<<checkpoint<<" prior optimizer endpoint requires new stationarity check\n";
      }
      double total=0;for(size_t d=0;d<e.w.size();++d){need(isfinite(e.w[d])&&e.w[d]>=0,"Invalid checkpoint source mass");total+=e.w[d];}
      need(abs(total-1)<1e-8,"Invalid checkpoint simplex mass");
      need(e.iteration>=0,"Invalid checkpoint iteration");
      vector<unsigned char>allowed(e.w.size(),0);for(int d:m.active)allowed[d]=1;
      for(size_t d=0;d<e.w.size();++d)need(allowed[d]||e.w[d]==0,"Checkpoint mass outside source roster");
      // Legacy projected-gradient fits can stop at a singular boundary.
      // Use a nearby interior starting point, not a permanent source floor.
      bool boundary=false;for(int d:m.active)if(e.w[d]==0)boundary=true;
      if(sig==contract&&boundary)for(int d:m.active)e.w[d]=(1-1e-6)*e.w[d]+1e-6/n;
    } else if(old)throw runtime_error("Changed model inputs: use a fresh ATAC ambient fit directory");
  }
  if(e.converged)return e;
  Evaluation fit=m.evaluate(e.w,sx,false);if(!fit.n)return e;e.ll=fit.ll;
  auto tied_ascent=[&](const Evaluation& v){
    int vertex=-1;
    double gain=m.o.tolerance;
    for(int d:m.active)if(v.bonus[d]>0 && v.gradient[d]+v.bonus[d]>gain){
      gain=v.gradient[d]+v.bonus[d];vertex=d;
    }
    return vertex;
  };
  for(;e.iteration<m.o.iterations;++e.iteration) {
    double residual=projected_residual(e.w,fit.gradient,m.active),change=0,alpha=0;
    bool accepted=false;
    int vertex=residual<=m.o.tolerance?tied_ascent(fit):-1;
    if(residual<=m.o.tolerance&&vertex<0)e.converged=true;
    else {
      vector<double>w(n),g(n),direction;
      for(size_t j=0;j<n;++j){w[j]=e.w[m.active[j]];g[j]=-fit.gradient[m.active[j]];}
      bool qp=simplex_direction(w,g,B,direction);
      if(!qp||!(dot(g,direction)<0)) {
        B=identity_matrix(n);
        vector<double>x=e.w;double scale=1;for(int d:m.active)scale=max(scale,abs(fit.gradient[d]));
        for(int d:m.active)x[d]+=fit.gradient[d]/scale;
        auto projected=simplex(x,m.active);direction.resize(n);
        for(size_t j=0;j<n;++j)direction[j]=projected[m.active[j]]-w[j];
      }
      double slope=-dot(g,direction);alpha=1;
      if(vertex>=0){
        for(size_t j=0;j<n;++j)direction[j]=(m.active[j]==vertex?1.:0.)-w[j];
        slope=fit.gradient[vertex]+fit.bonus[vertex];
        residual=max(residual,slope);
      }
      // Approach boundary optima without imposing a permanent positive floor.
      for(size_t j=0;j<n;++j)if(direction[j]<0&&w[j]>0)alpha=min(alpha,.995*w[j]/-direction[j]);
      Evaluation candidate;vector<double>proposal;
      for(int ls=0;ls<50;++ls) {
        proposal=e.w;change=0;
        for(size_t j=0;j<n;++j){proposal[m.active[j]]=max(0.0,w[j]+alpha*direction[j]);change=max(change,abs(proposal[m.active[j]]-w[j]));}
        double total=accumulate(proposal.begin(),proposal.end(),0.0);for(double&v:proposal)v/=total;
        candidate=m.evaluate(proposal,sx,false);
        const double improvement=(candidate.ll-fit.ll)/fit.n;
        const double roundoff=64*numeric_limits<double>::epsilon()*max(1.0,abs(fit.ll)/fit.n);
        if(improvement+roundoff>=1e-4*alpha*slope){accepted=true;break;}
        ++m.line_search_rejections;alpha*=.5;
      }
      if(accepted) {
        vector<double>s(n),y(n);for(size_t j=0;j<n;++j){s[j]=proposal[m.active[j]]-w[j];y[j]=fit.gradient[m.active[j]]-candidate.gradient[m.active[j]];}
        const auto Bs=multiply(B,s);const double sBs=dot(s,Bs),sy=dot(s,y);
        // A switch is not curvature information for the previous branch.
        if(vertex>=0 || candidate.branch!=fit.branch)B=identity_matrix(n);
        else if(sBs>1e-24&&isfinite(sBs)&&isfinite(sy)) {
          if(sy<.2*sBs){const double theta=.8*sBs/(sBs-sy);for(size_t j=0;j<n;++j)y[j]=theta*y[j]+(1-theta)*Bs[j];}
          const double sty=dot(s,y);
          if(sty>0&&isfinite(sty))for(size_t i=0;i<n;++i)for(size_t j=0;j<n;++j)B[i*n+j]+=y[i]*y[j]/sty-Bs[i]*Bs[j]/sBs;
        }
        e.w=std::move(proposal);fit=std::move(candidate);e.ll=fit.ll;
        residual=projected_residual(e.w,fit.gradient,m.active);e.converged=residual<=m.o.tolerance&&tied_ascent(fit)<0;
      } else cerr<<"PROFILE line search stalled SX"<<sx<<" start="<<restart<<'\n';
    }
    const string tmp=checkpoint+".tmp";ofstream f(tmp);
    f<<setprecision(17)<<signature<<'\n'<<e.iteration+1<<' '<<e.converged<<' '<<e.ll<<'\n';
    for(double v:e.w)f<<v<<' ';
    f<<'\n';
    for(double v:B)f<<v<<' ';
    f<<'\n';
    f.close();need(bool(f),"Cannot commit model checkpoint");publish(tmp,checkpoint);
    cerr<<"PROFILE SX"<<sx<<" start="<<restart<<" iteration="<<e.iteration+1<<" ll="<<setprecision(12)<<e.ll<<" change="<<change<<" projected_gradient="<<residual<<" line_scale="<<alpha<<" converged="<<e.converged<<'\n';
    if(e.converged||!accepted)break;
  }
  return e;
}


// Read the completed discovery table, never the training optimizer. The
// caller partitions by physical fragment/block before donor likelihoods
// are encoded: the native record has no read name or genomic position.
static void score_held_out(const Model &m,const SelectedAmbientProfiles *selected) {
  if(m.o.held_out.empty())return;
  map<string,size_t> samples;
  for(size_t i=0;i<m.samples.size();++i)samples[m.samples[i]]=i;
  map<string,vector<double>> profiles;
  if(!selected){
    for(const auto& line:lines(m.o.out+".ambient_endpoint_profile.tsv")){
      auto row=split(line);
      if(row.front()=="profile_id")continue;
      auto& w=profiles[row.at(0)];
      if(w.empty())w.resize(samples.size());
      w.at(stoul(row.at(1)))=stod(row.at(3));
    }
  }
  using File=pair<dev_t,ino_t>;
  auto physical=[](const string& path){
    struct stat s;
    need(stat(path.c_str(),&s)==0,"Cannot read fragment bucket "+path);
    return File(s.st_dev,s.st_ino);
  };
  set<File> discovery;
  for(const auto& bucket:m.buckets)discovery.insert(physical(bucket.path));
  vector<Bucket> buckets;
  // The index stores only offsets, just as in discovery. Open a single
  // evaluation window on demand, independent of total fragment count.
  map<string,CellRange> ranges;
  for(const string& line:lines(m.o.held_out)){
    auto v=split(line);
    if(v[0]=="path")continue;
    need(v.size()==2,"Held-out manifest needs path and rows");
    need(!discovery.count(physical(v[0])),"Discovery bucket reused as held-out evidence: "+v[0]);
    const size_t n=stoull(v[1]);
    need(n<=numeric_limits<size_t>::max()/m.stride,"Held-out bucket size overflow");
    Mapping data(v[0],n,m.stride,m.o.cell_bytes);
    for(size_t i=0;i<n;){
      string key((const char*)data.row(i),16);
      size_t j=i+1;
      while(j<n&&!memcmp(key.data(),data.row(j),16))++j;
      need(ranges.emplace(key,CellRange{i,j,0,buckets.size()}).second,"Repeated held-out cell: "+key);
      i=j;
    }
    buckets.push_back({v[0],n,{}});
  }
  ifstream fits(m.o.out+".candidate_fits.tsv");
  const string path=m.o.out+".held_out_scores.tsv";
  ofstream out(path+".tmp");
  string line;
  need(bool(getline(fits,line)),"No discovery fit table");
  const auto header=SelectedAmbientProfiles::columns(line);
  out<<setprecision(17)<<"barcode\thypothesis_id\tdonor_genotype\tprofile_id\tendpoint\tfitted_identity"
    "\tsource_exclusion_status\tscoring_profile_renormalization_denominator\tparent1\tparent2"
    "\teffective_identity\tscoring_c\tscoring_r\tmodel_version\tmodel_mode\tfit_method_version"
    "\tcontamination_status\tparental_fraction_status\tdiscovery_log_likelihood"
    "\theld_out_fragments\theld_out_log_likelihood\theld_out_status\n";
  struct Frozen {
    vector<string> row;
    size_t a=0,d=0;
    double c=0,r=0,ll=0;
    bool valid=false;
  };
  vector<Frozen> block;
  size_t open_index=buckets.size();
  unique_ptr<Mapping> data;
  LikelihoodCache expq;
  vector<double> q(samples.size());
  auto flush=[&]() {
    if(block.empty())return;
    const auto& head=block.front().row;
    auto value=[&](const string& field)->const string&{return head.at(header.at(field));};
    const string& cb=value("barcode");
    const SelectedAmbientState* st=selected?selected->find(cb):nullptr;
    const string endpoint=st?st->selected_endpoint:selected?"NA":value("endpoint");
    const string receiver=st?st->identity:selected?"NA":value("fitted_identity");
    const string mask=st?st->scoring_profile_status:selected?"NA":value("source_exclusion_status");
    const double z=st?st->denominator:selected?NAN:stod(value("scoring_profile_renormalization_denominator"));
    auto range=ranges.find(cb);
    const bool available=any_of(block.begin(),block.end(),[](const Frozen& f){return f.valid;});
    size_t count=0;
    if(range!=ranges.end()&&available){
      vector<double> w(samples.size(),0);
      if(selected){
        need(st&&st->available(),"Missing frozen receiver state");
        for(const auto& item:selected->scoring_profile_indices(*st))
          if(item.second>0)w.at(item.first)=item.second;
      }else{
        w=profiles.at(value("profile_id"));
        if(mask=="hard_source_exclusion"){
          for(const auto& name:split(receiver,'+'))w.at(samples.at(name))=0;
          for(double& weight:w)weight/=z;
        }
      }
      const auto& span=range->second;
      if(span.cell!=open_index){
        data.reset();
        open_index=span.cell;
        const auto& b=buckets.at(open_index);
        data.reset(new Mapping(b.path,b.rows,m.stride,m.o.cell_bytes));
      }
      for(size_t i=span.start;i<span.end;++i){
        const unsigned char *record=data->row(i);
        double bg=0;
        for(size_t j=0;j<w.size();++j){
          float x;
          memcpy(&x,record+20+4*j,4);
          need(isfinite(x)&&x<=1e-4,"Invalid held-out donor likelihood");
          q[j]=expq(x);bg+=w[j]*q[j];
        }
        for(auto& f:block)if(f.valid)
          f.ll+=log(max(1e-300,(1-f.c)*(f.r*q[f.a]+(1-f.r)*q[f.d])+f.c*bg));
        ++count;
      }
    }
    for(const Frozen& fit:block){
      auto get=[&](const string& field)->const string&{return fit.row.at(header.at(field));};
      out<<cb<<'\t'<<get("hypothesis_id")<<'\t'<<get("donor_genotype")<<'\t'
         <<get("profile_id")<<'\t'<<endpoint<<'\t'<<receiver<<'\t'<<mask<<'\t'<<z;
      for(const char *field:{"parent1","parent2","effective_identity","scoring_c","scoring_r",
                    "model_version","model_mode","fit_method_version","contamination_status",
                    "parental_fraction_status","log_likelihood"})out<<'\t'<<get(field);
      out<<'\t'<<(fit.valid?count:0)<<'\t';
      put_value(out,fit.valid&&count,fit.ll);
      out<<'\t'<<(!fit.valid?"DISCOVERY_UNAVAILABLE":!count?"NO_HELD_OUT_FRAGMENTS":"PASS")<<'\n';
    }
    block.clear();
  };
  while(getline(fits,line)){
    Frozen f;
    f.row=split(line);
    const auto get=[&](const string& field)->const string&{return f.row.at(header.at(field));};
    if(!block.empty()&&(block.front().row[header.at("barcode")]!=get("barcode") ||
        block.front().row[header.at("profile_id")]!=get("profile_id")))flush();
    f.valid=get("scoring_c")!="NA"&&get("scoring_r")!="NA";
    if(f.valid){
      f.c=stod(get("scoring_c"));f.r=stod(get("scoring_r"));
      f.a=samples.at(get("parent1"));
      f.d=get("parent2")=="NA"?f.a:samples.at(get("parent2"));
    }
    block.push_back(std::move(f));
  }
  flush();out.close();
  need(bool(out)&&fits.eof(),"Held-out score publication failed");
  publish(path+".tmp",path);
}



struct SelectedWriterLock {
  int fd;
  explicit SelectedWriterLock(const string &path):fd(open(path.c_str(),O_CREAT|O_RDWR|O_CLOEXEC,0664)) {
    need(fd>=0,"Cannot open selected fit lock: "+path);
    if(flock(fd,LOCK_EX)!=0) {
      close(fd);
      throw runtime_error("Cannot acquire selected fit lock: "+path);
    }
  }
  ~SelectedWriterLock(){close(fd);}
  SelectedWriterLock(const SelectedWriterLock&)=delete;
  SelectedWriterLock& operator=(const SelectedWriterLock&)=delete;
};

static bool selected_row_matches(const string &line,const Cell &cell,const Candidate &candidate) {
  const string key=cell.barcode+'\t'+candidate.id+'\t'+candidate.identity+'\t';
  return line.compare(0,key.size(),key)==0 && count(line.begin(),line.end(),'\t')==24 &&
         line.substr(line.rfind('\t')+1)==FIXED_PROFILE_VERSION;
}

static bool selected_shard_coverage(const string &path,const string &saved_rows,
                                    const Model &m,vector<size_t> &covered) {
  ifstream in(path);
  const Cell *cell=nullptr;
  string line;
  size_t candidate=0;
  uint64_t rows=0;
  while(getline(in,line)) {
    if(in.eof() || line.size()<17 || line[16]!='\t')return false;
    if(!cell || line.compare(0,16,cell->barcode)!=0) {
      const string barcode=line.substr(0,16);
      if(cell && (candidate!=cell->candidates.size() || cell->barcode>=barcode))return false;
      const auto next=m.cell_index.find(barcode);
      if(next==m.cell_index.end())return false;
      covered.push_back(next->second);
      cell=&m.cells[next->second];
      candidate=0;
    }
    if(candidate>=cell->candidates.size() || !selected_row_matches(line,*cell,cell->candidates[candidate]))
      return false;
    ++candidate;
    ++rows;
  }
  return in.eof() && !in.bad() && (!cell || candidate==cell->candidates.size()) &&
         saved_rows==to_string(rows);
}

template<bool Bounded> struct SelectedColumns {
  FragmentColumn<Bounded> q,b,h,second;
};

template<bool Bounded,class Emit> static void fit_selected_cell(
    SelectedColumns<Bounded> &columns,Mapping &data,LikelihoodCache &likelihood,size_t start,size_t n,
    uint64_t budget,const vector<double> &w,const Cell &cell,const SelectedAmbientState *state,
    const string &failure,ostream &output,Emit &emit) {
  auto &q=columns.q, &b=columns.b, &h=columns.h;
  const uint64_t slots=(budget-Mapping::window_bytes(budget))/sizeof(double)/5;
  if(failure.empty()) {
    q.reset(n,w.size(),slots,[&](size_t first,size_t last,double *dest) {
      for(size_t f=first;f<last;++f) {
        const unsigned char *record=data.row(start+f);
        for(size_t d=0;d<w.size();++d) {
          float x;
          memcpy(&x,record+20+4*d,sizeof(x));
          need(isfinite(x)&&x<=1e-4,"Invalid donor likelihood");
          *dest++=likelihood(x);
        }
      }
    });
    // Preserve donor likelihood validation when every candidate is ineligible.
    if(Bounded && none_of(cell.candidates.begin(),cell.candidates.end(),[](const Candidate &c){return c.valid;}))
      for(size_t f=0;f<n;++f)q.row(f);
    b.reset(n,1,slots,[&](size_t first,size_t last,double *dest) {
      for(size_t f=first;f<last;++f) {
        const double *row=q.row(f);
        double sum=0;
        for(size_t d=0;d<w.size();++d)sum+=w[d]*row[d];
        *dest++=sum;
      }
    });
  }
  double background_ll=numeric_limits<double>::quiet_NaN();
  for(const Candidate &candidate:cell.candidates) {
    Fit fit;
    string reason=candidate.valid?failure:"CANDIDATE_OUTSIDE_PANEL";
    if(reason.empty()) {
      h.reset(n,1,slots,[&](size_t first,size_t last,double *dest) {
        for(size_t f=first;f<last;++f){
          const double *row=q.row(f);
          *dest++=three_component?row[candidate.donors.front()]:expectation(row,candidate);
        }
      });
      if(three_component && candidate.pair())
        columns.second.reset(n,1,slots,[&](size_t first,size_t last,double *dest) {
          for(size_t f=first;f<last;++f)*dest++=q.row(f)[candidate.donors.back()];
        });
      fit=fit_candidate(h,columns.second,b,candidate.pair(),true,slots,&background_ll);
    }
    emit(output,cell,candidate,fit,state,reason);
  }
}

static bool valid_sha256(const string &value) {
  return value.size()==64 && value.find_first_not_of("0123456789abcdef")==string::npos;
}

static string selected_bucket_stamp(const string &path) {
  char *resolved=realpath(path.c_str(),nullptr);
  need(resolved!=nullptr,"Cannot resolve selected evidence bucket: "+path);
  string physical(resolved);
  free(resolved);
  const string observation=identity_file_observation(physical);
  need(observation!="MISSING","Missing selected evidence bucket: "+physical);
  // The same shared file can have different client-local device numbers.
  return physical+observation.substr(observation.find(':'));
}

struct SelectedCheckpoint {
  string digest, rows, bucket_stamp, key, producer, inputs, method;
  void read(const string &path) {
    ifstream state(path);
    string more;
    if(!getline(state,key) || !getline(state,digest) || !valid_sha256(digest) || !getline(state,rows)) return;
    const auto fields=split(key,'|');
    // The V1 writer used the V4 fixed-profile evaluator. Its executable hash
    // is build provenance; all six named input digests and the bucket still bind the fit.
    if(fields.size()==9 && fields[0]=="ATAC_SELECTED_SHARD_SHA256_V1") {
      if(getline(state,more)) return;
      method="ATAC_LINKED_CK_FIXED_PROFILE_V4";
      producer=fields[1];
    } else if(fields.size()==10 && fields[0]=="ATAC_SELECTED_SHARD_V2") {
      if(!getline(state,bucket_stamp) || bucket_stamp.empty() || getline(state,more)) return;
      method=fields[1];
      producer=fields[2];
    } else return;
    if(valid_sha256(producer) && all_of(fields.end()-7,fields.end(),valid_sha256))
      inputs=key.substr(key.size()-7*65);
  }
};

static void save_selected_checkpoint(const string &path, const string &key, const string &digest,
                                     const string &rows, const string &bucket_stamp) {
  ofstream state(path+".tmp");
  state<<key<<'\n'<<digest<<'\n'<<rows<<'\n'<<bucket_stamp<<'\n';
  state.close();
  need(bool(state),"Fixed-profile checkpoint write failed");
  publish(path+".tmp",path);
}

// Refit only per-candidate contamination against the already selected native
// source profile. New final-ledger candidate keys do not retrain the library.
static int fit_selected(Model &m) {
  SelectedWriterLock writer(m.o.out+".lock");
  SelectedAmbientProfiles profiles;
  profiles.load(m.o.selected_profile, m.o.selected_state);
  const string producer=identity_sha256("/proc/"+to_string(getpid())+"/exe");
  const string schema=string("ATAC_SELECTED_SHARD_V2|")+FIXED_PROFILE_VERSION+'|'+producer;
  string inputs;
  for(const string &path:vector<string>{m.o.samples,m.o.sources,m.o.evidence,
      m.o.candidates,m.o.selected_profile,m.o.selected_state})
    inputs+='|'+identity_sha256(path);
  set<string> bucket_paths;
  for(const Bucket &bucket:m.buckets)
    need(bucket_paths.insert(bucket.path).second,"Duplicate selected evidence bucket: "+bucket.path);
  for(const Cell &cell:m.cells) {
    set<string> ids;
    for(const Candidate &candidate:cell.candidates)
      need(ids.insert(candidate.id).second,"Duplicate selected hypothesis ID for "+cell.barcode);
  }
  vector<string> errors(m.buckets.size());
  vector<vector<size_t>> covered(m.buckets.size());
  vector<unsigned char> reused(m.buckets.size(),0), changed_build(m.buckets.size(),0);
  vector<size_t> blocked_cells(m.buckets.size(),0);
  vector<unsigned char> seen(m.cells.size(),0);
  auto emit = [&](ostream &out, const Cell &cell, const Candidate &candidate,
                  const Fit &fit, const SelectedAmbientState *state, const string &failure) {
    const bool valid=failure.empty() && fit.n;
    const bool usable=valid && fit.status!="UNIDENTIFIABLE";
    string status = !failure.empty() ? failure : !fit.n ? "NO_CALLABLE_FRAGMENTS" :
                    fit.status == "UPPER_BOUNDARY" ? "PASS" : fit.status;
    out << cell.barcode << '\t' << candidate.id << '\t' << candidate.identity << '\t';
    put_value(out,usable,fit.rho);out<<'\t';
    put_balance(out,candidate,fit,valid);
    out << '\t' << (state ? state->profile_id : "unavailable") << '\t' << status << '\t';
    put_value(out,valid,fit.ll);out<<'\t';
    put_value(out,usable,fit.lo);out<<'\t';put_value(out,usable,fit.hi);
    out<<'\t'<<fit.status<<'\t'<<fit.n;
    put_details(out,candidate,fit,failure);
    out<<'\t'<<FIXED_PROFILE_VERSION<<'\n';
  };
#pragma omp parallel for num_threads(m.o.threads) schedule(dynamic,1)
  for(size_t bi=0; bi<m.buckets.size(); ++bi) {
    try {
      const Bucket &bucket=m.buckets[bi];
      string target=m.o.out+".bucket"+to_string(bi)+".tsv", receipt=target+".state";
      const string bucket_stamp=selected_bucket_stamp(bucket.path);
      SelectedCheckpoint saved;
      saved.read(receipt);
      const bool same_inputs=saved.method==FIXED_PROFILE_VERSION && saved.inputs.size()==inputs.size()+65 &&
                             saved.inputs.compare(0,inputs.size(),inputs)==0;
      const string bucket_sha=(same_inputs && saved.bucket_stamp==bucket_stamp)
                              ? saved.inputs.substr(inputs.size()+1) : identity_sha256(bucket.path);
      const string scientific_inputs=inputs+'|'+bucket_sha;
      const string input_key=schema+scientific_inputs;
      if(same_inputs && saved.inputs==scientific_inputs && ifstream(target).good() &&
         identity_sha256(target)==saved.digest && selected_shard_coverage(target,saved.rows,m,covered[bi])) {
        need(selected_bucket_stamp(bucket.path)==bucket_stamp,"Evidence changed during selected fit: "+bucket.path);
        changed_build[bi]=saved.producer!=producer;
        if(saved.key!=input_key || saved.bucket_stamp!=bucket_stamp)
          save_selected_checkpoint(receipt,input_key,saved.digest,saved.rows,bucket_stamp);
        reused[bi]=1;
        continue;
      }
      covered[bi].clear();
      uint64_t expected_rows=0;
      ofstream output(target+".tmp");
      need(bool(output),"Cannot write fixed-profile candidate shard");
      output<<setprecision(17);
      Mapping data(bucket.path,bucket.rows,m.stride,m.o.cell_bytes);
      LikelihoodCache likelihood;
      vector<double>w;
      SelectedColumns<false> dense;
      SelectedColumns<true> blocked;
      bool using_dense=true;
      string previous;
      for(uint64_t start=0,end=0;start<bucket.rows;start=end) {
        const unsigned char *record=data.row(start);
        const string barcode(reinterpret_cast<const char*>(record),16);
        need(previous.empty() || previous<barcode,"Unsorted selected evidence bucket: "+bucket.path);
        previous=barcode;
        end=start+1;
        while(end<bucket.rows && memcmp(barcode.data(),data.row(end),16)==0)++end;
        const auto ci=m.cell_index.find(barcode);
        if(ci==m.cell_index.end())continue;
        covered[bi].push_back(ci->second);
        const Cell &cell=m.cells[ci->second];
        expected_rows+=cell.candidates.size();
        const SelectedAmbientState *state=profiles.find(barcode);
        string failure;
        if(!state||!state->available())failure="SELECTED_PROFILE_UNAVAILABLE";
        w.assign(m.samples.size(),0);
        if(failure.empty()) {
          need(state->assay=="atac"||state->assay=="ATAC","Selected profile assay is not ATAC");
          for(const auto &source:profiles.scoring_profile_indices(*state)) {
            if(source.second<=0)continue;
            if(source.first<0 || size_t(source.first)>=m.samples.size()) {failure="UNRESOLVED_SOURCE_PROFILE";break;}
            if(profiles.profiles.at(state->profile_id).at(source.first).label!=m.samples[source.first]) {failure="SOURCE_SAMPLE_ORDER_MISMATCH";break;}
            w[source.first]=source.second;
          }
        }
        size_t n=end-start;
        const bool fits=dense_cell_fits(n,w.size(),m.o.cell_bytes);
        if(fits!=using_dense) {
          if(using_dense)dense=SelectedColumns<false>();
          else blocked=SelectedColumns<true>();
          using_dense=fits;
        }
        if(fits)fit_selected_cell(dense,data,likelihood,start,n,m.o.cell_bytes,w,cell,state,failure,output,emit);
        else {
          if(failure.empty())++blocked_cells[bi];
          fit_selected_cell(blocked,data,likelihood,start,n,m.o.cell_bytes,w,cell,state,failure,output,emit);
        }
      }
      output.close();
      need(bool(output),"Fixed-profile shard close failed");
      const string digest=identity_sha256(target+".tmp");
      publish(target+".tmp",target);
      need(selected_bucket_stamp(bucket.path)==bucket_stamp,"Evidence changed during selected fit: "+bucket.path);
      save_selected_checkpoint(receipt,input_key,digest,to_string(expected_rows),bucket_stamp);
    } catch(const exception &e) {errors[bi]=e.what();}
  }
  for(const string&error:errors)need(error.empty(),error);
  const string target=m.o.out+".candidate_fits.tsv";
  ofstream out(target+".tmp");
  out<<setprecision(17)<<"barcode\thypothesis_id\tdonor_genotype\tcontamination_fraction\tparental_fraction\tprofile_id\tfit_status\tlog_likelihood\tcontamination_ci_low\tcontamination_ci_high\tnative_fit_status\tinformative_fragments"<<fit_fields<<"\tmodel_version\n";
  for(size_t bi=0;bi<m.buckets.size();++bi){
    ifstream part(m.o.out+".bucket"+to_string(bi)+".tsv");
    need(bool(part),"Fixed-profile candidate shard absent");
    string line;
    for(size_t ci:covered[bi]) {
      const Cell &cell=m.cells[ci];
      need(!seen[ci],"Cell in multiple selected evidence buckets: "+cell.barcode);
      seen[ci]=1;
      for(const Candidate &candidate:cell.candidates) {
        need(bool(getline(part,line)) && !part.eof(),"Missing fixed-profile candidate row");
        need(selected_row_matches(line,cell,candidate),
             "Unexpected fixed-profile candidate key or schema: "+cell.barcode);
        out<<line<<'\n';
      }
    }
    need(!getline(part,line) && part.eof() && !part.bad(),"Unexpected trailing fixed-profile candidate row");

  }
  for(size_t c=0;c<m.cells.size();++c)if(!seen[c])for(const Candidate &candidate:m.cells[c].candidates)emit(out,m.cells[c],candidate,Fit(),profiles.find(m.cells[c].barcode),"NO_CALLABLE_FRAGMENTS");
  out.close();need(bool(out),"Fixed-profile candidate output failed");publish(target+".tmp",target);
  score_held_out(m,&profiles);
  if(count(changed_build.begin(),changed_build.end(),1))
    cerr<<"Warning: ATAC fitter build changed; reused shards with matching method and scientific inputs.\n";
  cerr<<"Fixed-profile shards: reused="<<count(reused.begin(),reused.end(),1)
      <<" computed="<<count(reused.begin(),reused.end(),0)
      <<" bounded_cells="<<accumulate(blocked_cells.begin(),blocked_cells.end(),size_t(0))<<'\n';
  return 0;
}

int main(int argc,char**argv) {
  try {
    Model m;
    for(int i=1;i<argc;++i) {
      string k=argv[i];
      if(k=="--help") {
        cout<<VERSION<<" optimizer="<<OPTIMIZER_VERSION<<" --samples TXT --evidence MANIFEST --candidates TSV --sources TXT --out PREFIX [--model three-component|two-component] [--held-out-evidence MANIFEST] [--threads N --max-iterations N --restarts N --max-cell-bytes BYTES]\n"
            <<"Default: three-component. Held-out fragments are scored without refitting.\n"
            <<"Cells exceeding the dense workspace use the bounded fragment evaluator.\n";
        return 0;
      }
      need(i+1<argc,"Missing value "+k);
      string v=argv[++i];
      if(k=="--model"){
        need(v=="three-component" || v=="two-component","--model requires three-component or two-component");
        three_component=v=="three-component";
        VERSION=three_component?"ATAC_LINKED_CK_V5_3C":"ATAC_LINKED_CK_V5_2C";
        FIXED_PROFILE_VERSION=three_component?"ATAC_LINKED_CK_FIXED_PROFILE_V5_3C":"ATAC_LINKED_CK_FIXED_PROFILE_V5_2C";
      }
      else if(k=="--held-out-evidence")m.o.held_out=v;
      else if(k=="--samples")m.o.samples=v;
      else if(k=="--evidence")m.o.evidence=v;
      else if(k=="--candidates")m.o.candidates=v;
      else if(k=="--sources")m.o.sources=v;
      else if(k=="--out")m.o.out=v;
      else if(k=="--selected-profile")m.o.selected_profile=v;
    else if(k=="--selected-state")m.o.selected_state=v;
    else if(k=="--threads")m.o.threads=stoi(v);
      else if(k=="--max-iterations")m.o.iterations=stoi(v);
      else if(k=="--restarts")m.o.restarts=stoi(v);
      else if(k=="--tolerance")m.o.tolerance=stod(v);
      else if(k=="--max-cell-bytes") {
        need(!v.empty() && v.find_first_not_of("0123456789")==string::npos,"Invalid --max-cell-bytes");
        m.o.cell_bytes=stoull(v);
      }
      else throw runtime_error("Unknown option "+k);
    }
    need(!m.o.out.empty()&&m.o.threads>0&&m.o.iterations>0&&m.o.restarts>0&&
         isfinite(m.o.tolerance)&&m.o.tolerance>0&&m.o.cell_bytes>0,"Invalid options");
    m.samples=lines(m.o.samples);
    need(!m.samples.empty(),"Empty samples");
    map<string,int>index;
    for(size_t d=0;d<m.samples.size();++d)need(index.emplace(m.samples[d],d).second,"Duplicate donor");
    for(const string&s:lines(m.o.sources)) {
      auto i=index.find(s);
      need(i!=index.end(),"Source absent from full panel: "+s);
      m.active.push_back(i->second);
    }
    sort(m.active.begin(),m.active.end());
    m.active.erase(unique(m.active.begin(),m.active.end()),m.active.end());
    need(!m.active.empty(),"Empty source roster");
    m.stride=20+4*m.samples.size();
    // to_string rounds sub-micro tolerances to the same "0.000000", which
    // incorrectly reuses a converged coarse fit after a stricter request.
    ostringstream tolerance;
    tolerance << setprecision(17) << m.o.tolerance;
    string contract=string(VERSION)+"|"+file_id(m.o.samples)+"|"+file_id(m.o.candidates)+"|"+file_id(m.o.sources)+"|"+to_string(m.o.restarts)+"|"+tolerance.str();
    for(const string&s:lines(m.o.evidence)) {
      auto v=split(s);
      if(v[0]=="path")continue;
      need(v.size()==2,"Evidence manifest needs path and rows");
      const uint64_t rows=stoull(v[1]);
      need(rows<=numeric_limits<size_t>::max()/m.stride,"Fragment bucket size overflows address space");
      Bucket b {
        v[0],rows,{}
      };
      m.buckets.push_back(b);
      contract+="|"+file_id(b.path);
    }
    auto crows=lines(m.o.candidates);
    need(!crows.empty(),"Empty candidate table");
    auto head=split(crows[0]);
    map<string,size_t>cols;
    for(size_t i=0;i<head.size();++i)cols[head[i]]=i;
    for(const auto&name: {
      "barcode","hypothesis_id","donor_genotype","current_donor_genotype"
    }
    )need(cols.count(name),string("Missing candidate field ")+name);
    for(size_t row=1;row<crows.size();++row) {
      auto v=split(crows[row]);
      need(v.size()>=head.size(),"Malformed candidate row");
      string cb=v[cols["barcode"]];
      need(cb.size()==16,"Expected normalized barcode");
      size_t ci;
      if(!m.cell_index.count(cb)) {
        ci=m.cells.size();
        m.cell_index[cb]=ci;
        Cell c;
        c.barcode=cb;
        m.cells.push_back(c);
      }
      else ci=m.cell_index.at(cb);
      Candidate c;
      c.id=v[cols["hypothesis_id"]];
      c.identity=v[cols["donor_genotype"]];
      c.current=c.identity==v[cols["current_donor_genotype"]];
      if(cols.count("decision_eligible")) {
        const string flag=v[cols["decision_eligible"]];
        need(flag=="0"||flag=="1","decision_eligible must be 0 or 1");
        c.decision_eligible=flag=="1";
      }
      for(const string&d:split(c.identity,'+')) {
        if(!index.count(d)){need(!m.o.selected_profile.empty(),"Candidate absent from full panel: "+d);c.valid=false;}
        else c.donors.push_back(index.at(d));
      }
      need(!m.o.selected_profile.empty()||(!c.donors.empty()&&c.donors.size()<=2),"ATAC DNA candidate requires one or two donor copies");
      if(c.donors.empty()||c.donors.size()>2)c.valid=false;
      c.reversed=c.pair()&&c.donors.front()>c.donors.back();
      sort(c.donors.begin(), c.donors.end());
      m.cells[ci].candidates.push_back(c);
    }
    vector<string>().swap(crows);
    cerr<<VERSION<<" model="<<mode()<<" cells="<<m.cells.size()<<" donors="<<m.samples.size()<<" sources="<<m.active.size()<<" buckets="<<m.buckets.size()<<" threads="<<m.o.threads<<" evidence_budget=1_per_fragment max_cell_working_bytes="<<m.o.cell_bytes<<'\n';
    if(!m.o.selected_profile.empty() || !m.o.selected_state.empty()) {
      need(!m.o.selected_profile.empty() && !m.o.selected_state.empty(), "Both selected profile and state are required");
      return fit_selected(m);
    }
    SelectedWriterLock writer(m.o.out+".lock");
    m.prepare();
    string profiletmp=m.o.out+".ambient_endpoint_profile.tsv.tmp",fitstmp=m.o.out+".candidate_fits.tsv.tmp";
    ofstream profiles(profiletmp),fits(fitstmp);
    profiles<<setprecision(17)<<"profile_id\tsource_index\tsource_label\tglobal_profile_mass\tendpoint\tprofile_fit_status\n";
    fits<<setprecision(17)<<"barcode\thypothesis_id\tdonor_genotype\tendpoint\tcontamination_fraction\tlog_likelihood\tci_low\tci_high\tfit_status\tprofile_id\tsource_exclusion_status\tscoring_profile_renormalization_denominator\tfitted_identity\tinformative_fragments\tinformative_site_observations\tgeometry_alpha\tgeometry_orthogonal_norm\tdominant_parent_source_mass\tpair_discriminating_fragments\tprofile_fit_status\tnearest_rival_hypothesis_id\tnearest_rival_donor_genotype\tdelta_ll_vs_nearest_rival\tnearest_rival_discriminating_fragments\tnearest_rival_status\tcompetition_scope\tcompetition_status\tcompetition_expected_rival_count\tcompetition_rival_count\tcompetition_min_discriminating_fragments\twinner_hypothesis_id\twinner_donor_genotype\twinner_discriminating_fragments\twinner_comparison_status\tparental_fraction"<<fit_fields<<"\tmodel_version\n";
    for(int sx=0;sx<2;++sx) {
      Endpoint best;
      bool selected=false;
      for(int restart=0;restart<m.o.restarts;++restart) {
        Endpoint e=train(m,sx,restart,contract);
        if(!selected||(e.converged&&!best.converged)||(e.converged==best.converged&&e.ll>best.ll)) {
          best=e;
          selected=true;
        }
      }
      string id=string(VERSION)+"_SX"+to_string(sx),ps=best.converged?"PASS":"PROFILE_NOT_CONVERGED";
      for(size_t d=0;d<m.samples.size();++d)profiles<<id<<'\t'<<d<<'\t'<<m.samples[d]<<'\t'<<best.w[d]<<"\tSX"<<sx<<'\t'<<ps<<'\n';
      Evaluation e=m.evaluate(best.w,sx,true);
      for(size_t c=0;c<m.cells.size();++c) {
        const Cell&cell=m.cells[c];
        string fitted=e.receivers[c].empty()?"NA":e.receivers[c];
        for(size_t j=0;j<cell.candidates.size();++j) {
          const Candidate&ca=cell.candidates[j];
          Fit f;
          if(j<e.fits[c].size())f=e.fits[c][j];
          double mass=0;
          set<int>parents;
          for(const string&d:split(fitted,'+'))if(index.count(d))parents.insert(index.at(d));
          for(int d:parents)mass=max(mass,best.w[d]);
          string status=f.n?(best.converged?f.status:ps):"NO_CALLABLE_FRAGMENTS";
          fits<<cell.barcode<<'\t'<<ca.id<<'\t'<<ca.identity<<"\tSX"<<sx<<'\t';
          if(f.n&&f.status!="UNIDENTIFIABLE"&&best.converged)fits<<f.rho;
          else fits<<"NA";
          fits<<'\t';
          if(f.n)fits<<f.ll;
          else fits<<"NA";
          const bool measured=f.n&&f.status!="UNIDENTIFIABLE"&&best.converged;
          fits<<'\t';put_value(fits,measured,f.lo);fits<<'\t';put_value(fits,measured,f.hi);
          fits<<'\t'<<status<<'\t'<<id<<'\t'<<f.exclusion<<'\t'<<f.z<<'\t'<<fitted<<'\t'<<f.n<<'\t'<<f.sites<<'\t'<<f.alpha<<'\t'<<f.orth<<'\t'<<mass<<'\t'<<f.pair_fragments<<'\t'<<ps
              <<'\t'<<f.rival_id<<'\t'<<f.rival_identity<<'\t'<<f.rival_delta<<'\t'<<f.rival_fragments<<'\t'<<(best.converged?f.rival_status:"UNAVAILABLE")
              <<"\tALL_NON_EQUIVALENT\t"<<(best.converged?f.competition_status:"UNAVAILABLE")<<'\t'<<f.competition_expected<<'\t'<<f.competition_tested<<'\t'<<f.competition_min_fragments
              <<'\t'<<f.winner_id<<'\t'<<f.winner_identity<<'\t'<<f.winner_fragments<<'\t'<<(best.converged?f.winner_status:"UNAVAILABLE")<<'\t';
          put_balance(fits,ca,f,f.n&&best.converged);
          put_details(fits,ca,f,f.n&&!best.converged?ps:"");
          fits<<'\t'<<VERSION<<'\n';
        }
      }
    }
    profiles.close();
    fits.close();
    need(bool(profiles)&&bool(fits),"Native ATAC result write failed");
    publish(profiletmp,m.o.out+".ambient_endpoint_profile.tsv");
    publish(fitstmp,m.o.out+".candidate_fits.tsv");
    score_held_out(m,nullptr);
    string complete=m.o.out+".complete.tmp";
    ofstream done(complete);
    done<<contract<<"|optimizer="<<OPTIMIZER_VERSION<<'\n';
    done.close();
    need(bool(done),"Cannot commit fit completion");
    publish(complete,m.o.out+".complete");
    cerr<<"PROFILE evaluations="<<m.evaluations<<" line_search_rejections="<<m.line_search_rejections<<" preparation_seconds="<<m.preparation_seconds<<" evaluation_seconds="<<m.evaluation_seconds<<'\n';
    return 0;
  }
  catch(const exception&e) {
    cerr<<"ERROR: "<<e.what()<<'\n';
    return 1;
  }
}
