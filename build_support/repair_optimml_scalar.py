#!/usr/bin/env python3
"""Apply CellBouncer's scalar derivative/SE contract to its private optimML copy.

Only univariate evaluation and uncertainty export change. Optimizer steps,
likelihoods, priors, and the unrelated multivariate patches remain untouched.
This source-compatible restoration uses only the supplied optimML's
trans_log/trans_logit interface; that revision has no arbitrary-bound transform.
Public brent_solver.se is on the natural parameter scale; se_transformed is the
internal-coordinate value. Neither accessor includes a density Jacobian.
"""
from pathlib import Path
import re
import sys


def function(text, signature, replacement):
    start = text.index(signature)
    brace = text.index('{', start)
    depth, end = 1, brace + 1
    while depth:
        depth += (text[end] == '{') - (text[end] == '}')
        end += 1
    return text[:start] + replacement + text[end:]


EVALUATE = r'''void univar::eval_funcs(double x, bool do_ll, bool do_d1, bool do_d2){
    if ((do_d1 && !has_dll_dx) || (do_d2 && !has_d2ll_dx2) ||
        (do_d2 && (trans_log || trans_logit) && !has_dll_dx))
        throw std::runtime_error("Scalar derivative callback unavailable");
    const bool need_d1 = do_d1 || (do_d2 && (trans_log || trans_logit));
    x_t = x; df_dt_x = 1.0; d2f_dt2_x = 0.0;
    if (trans_log){
        x_t = exp(x); df_dt_x = x_t; d2f_dt2_x = x_t;
    } else if (trans_logit){
        const double ex = exp(-fabs(x));
        const double p = x >= 0 ? 1.0/(1.0+ex) : ex/(1.0+ex);
        x_t = p; df_dt_x = p*(1.0-p); d2f_dt2_x = df_dt_x*(1.0-2.0*p);
    }
    cur_ll_x = cur_dll_dx = cur_d2ll_dx2 = 0.0;
    if (nthread > 0){
        thread_compute_ll=do_ll; thread_compute_dll=need_d1; thread_compute_d2ll=do_d2;
        launch_threads();
    }
    for (int i=0; i<n_data; ++i){
        if (nthread>0){ add_job(i); continue; }
        prepare_data(i);
        const double w=weights.empty()?1.0:weights[i];
        if (w==0.0) continue;
        const double d1=need_d1?dll_dx(x_t,param_double_cur,param_int_cur):0.0;
        if(do_ll){
            const double y=ll_x(x_t,param_double_cur,param_int_cur);
            if(ll_data_points) data_ll[i]=y;
            cur_ll_x+=w*y;
        }
        if(need_d1) cur_dll_dx+=w*d1*df_dt_x;
        if(do_d2) cur_d2ll_dx2+=w*(d2ll_dx2(x_t,param_double_cur,param_int_cur)*df_dt_x*df_dt_x+d1*d2f_dt2_x);
    }
    if(nthread>0){ close_pool(); cur_ll_x+=ll_threads; cur_dll_dx+=dll_threads; cur_d2ll_dx2+=d2ll_threads; }
    if(has_prior){
        const double d1=need_d1?dll_dx_prior(x_t,params_prior_double,params_prior_int):0.0;
        if(do_ll) cur_ll_x+=ll_x_prior(x_t,params_prior_double,params_prior_int);
        if(need_d1) cur_dll_dx+=d1*df_dt_x;
        if(do_d2) cur_d2ll_dx2+=d2ll_dx2_prior(x_t,params_prior_double,params_prior_int)*df_dt_x*df_dt_x+d1*d2f_dt2_x;
    }
    // Throw on the calling thread, never from a worker thread.
    if((do_ll&&!std::isfinite(cur_ll_x)) || (need_d1&&!std::isfinite(cur_dll_dx)) ||
       (do_d2&&!std::isfinite(cur_d2ll_dx2)))
        throw std::runtime_error("Nonfinite scalar objective or derivative");
}'''
WORKER = r'''void univar::worker(int thread_idx){
    while(true){
        const int jid=get_next_job(); if(jid==-1) return;
        prepare_data(jid,thread_idx);
        const double w=weights.empty()?1.0:weights[jid];
        if(w==0.0) continue;
        const auto& dd=params_double_cur_thread[thread_idx];
        const auto& di=params_int_cur_thread[thread_idx];
        double y=0.0,d1=0.0,d2=0.0;
        try{
            if(thread_compute_ll) y=ll_x(x_t,dd,di);
            if(thread_compute_dll) d1=dll_dx(x_t,dd,di);
            if(thread_compute_d2ll) d2=d2ll_dx2(x_t,dd,di);
        }catch(...){ y=d1=d2=std::numeric_limits<double>::quiet_NaN(); }
        if(thread_compute_ll){
            if(ll_data_points) data_ll[jid]=y;
            std::unique_lock<std::mutex> lock(*ll_mutex); ll_threads+=w*y;
        }
        if(thread_compute_dll){ std::unique_lock<std::mutex> lock(*dll_mutex); dll_threads+=w*d1*df_dt_x; }
        if(thread_compute_d2ll){ std::unique_lock<std::mutex> lock(*d2ll_mutex);
            d2ll_threads+=w*(d2*df_dt_x*df_dt_x+d1*d2f_dt2_x); }
    }
}'''
SE = r'''if (this->has_d2ll_dx2){
        // Natural-scale observed information, including the actual prior.
        // Subtract L_x*g'' before dividing by g'^2; this also gives the right
        // scale when an optimum is only approximately stationary.
        try{
            eval_funcs(b,false,true,true);
            const double gp=df_dt_x;
            const double natural=(cur_d2ll_dx2-(cur_dll_dx/gp)*d2f_dt2_x)/(gp*gp);
            if (!root_found) se_status="optimizer_not_converged";
            else if (!(gp>0.0)) se_status="boundary_no_wald";
            else if (!std::isfinite(natural)) se_status="nonfinite_curvature";
            else if (natural==0.0) se_status="flat_information";
            else if (natural>0.0) se_status="nonnegative_curvature";
            else{
                se=sqrt(-1.0/natural); se_transformed=se/gp;
                se_found=std::isfinite(se)&&se>0.0;
                se_status=se_found?"natural_scale_curvature":"nonfinite_uncertainty";
            }
        }catch(...){ se_status="curvature_evaluation_failed"; }
    }'''


def patch(root):
    src=Path(root)/'src'
    path=src/'univar.cpp'; s=path.read_text()
    s='#include <stdexcept>\n#include <limits>\n'+s
    s=function(s,'void univar::eval_funcs(',EVALUATE)
    s=function(s,'void univar::worker(',WORKER)
    # Initialize accumulators before launching, avoiding a worker/reset race.
    s=function(s,'void univar::launch_threads()', '''void univar::launch_threads(){
        ll_threads=dll_threads=d2ll_threads=0.0;
        solver::launch_threads();
    }''')
    path.write_text(s)
    path=src/'brent.h'; s=path.read_text()
    s=s.replace('double se;', 'double se; // Natural parameter scale, NaN when unavailable.\n            double se_transformed;\n            std::string se_status;')
    path.write_text(s)
    path=src/'brent.cpp'; s='#include <limits>\n'+path.read_text()
    start=s.rindex('    if (this->has_d2ll_dx2){')
    end=s.index('    this->log_likelihood = eval_ll_x(b);',start)
    s=s[:start]+'    '+SE+'\n'+s[end:]
    m=re.search(r'double optimML::brent_solver::solve\([^)]*\)\s*\{',s)
    if not m: raise ValueError('Unrecognized optimML Brent solve signature')
    init=r'''
    root_found=false; se_found=false;
    se=se_transformed=std::numeric_limits<double>::quiet_NaN();
    se_status="optimizer_not_converged";
    auto classify_unbracketed = [&](double left, double right){
        se_status=has_d2ll_dx2?"boundary_or_unbracketed_no_wald":"curvature_callback_unavailable";
        if(has_dll_dx && has_d2ll_dx2){
            try{
                eval_funcs(left,false,true,true);
                const bool flat_left=cur_dll_dx==0.0 && cur_d2ll_dx2==0.0;
                eval_funcs(right,false,true,true);
                if(flat_left && cur_dll_dx==0.0 && cur_d2ll_dx2==0.0)
                    se_status="flat_information";
            }catch(...){ se_status="curvature_evaluation_failed"; }
        }
    };
'''
    s=s[:m.end()]+init+s[m.end():]
    s=s.replace('double ll_c = eval_ll_x(c);', 'double ll_c = eval_ll_x(c);\n            classify_unbracketed(a,c);')
    s=re.sub(r'(?:this->)?se\s*=\s*0(?:\.0)?\s*;', 'se = std::numeric_limits<double>::quiet_NaN();',s)
    path.write_text(s)


if __name__=='__main__':
    patch(sys.argv[1])
