#pragma once
#include <algorithm>
#include <cerrno>
#include <cstring>
#include <fcntl.h>
#include <spawn.h>
#include <map>
#include <mutex>
#include <sys/stat.h>
#include <stdexcept>
#include <string>
#include <sys/wait.h>
#include <unistd.h>
extern char **environ;
// The cluster pipeline uses the same coreutils SHA-256 tool for reference
// tables. Pass the path directly to the child and drain its short result.
static inline std::string identity_file_observation(const std::string& path) {
  struct stat st;
  if (path.empty() || stat(path.c_str(), &st)!=0) return "MISSING";
  return std::to_string(st.st_dev)+":"+std::to_string(st.st_ino)+":"+std::to_string(st.st_size)+":"+
         std::to_string(st.st_mtim.tv_sec)+":"+std::to_string(st.st_mtim.tv_nsec)+":"+
         std::to_string(st.st_ctim.tv_sec)+":"+std::to_string(st.st_ctim.tv_nsec);
}

static inline std::string identity_sha256(const std::string &path) {
  static std::mutex lock;
  static std::map<std::string,std::pair<std::string,std::string>> cached;
  const std::string before=identity_file_observation(path);
  {
    std::lock_guard<std::mutex> hold(lock);
    const auto found=cached.find(path);
    if (found!=cached.end() && found->second.first==before) return found->second.second;
  }
  const std::string absolute_arg=path.at(0)=='/' ? path : "./"+path;
  int fd[2];
  if(pipe2(fd,O_CLOEXEC)!=0) throw std::runtime_error("Cannot open checksum pipe");
  posix_spawn_file_actions_t actions;
  int status=posix_spawn_file_actions_init(&actions);
  pid_t child=-1;
  if(status==0) {
    status=posix_spawn_file_actions_adddup2(&actions,fd[1],STDOUT_FILENO);
    if(status==0) {
      char program[]="sha256sum", zero[]="--zero", end[]="--";
      char *args[]={program,zero,end,const_cast<char*>(absolute_arg.c_str()),nullptr};
      status=posix_spawnp(&child,program,&actions,nullptr,args,environ);
    }
    posix_spawn_file_actions_destroy(&actions);
  }
  close(fd[1]);
  if(status!=0) {
    close(fd[0]);
    throw std::runtime_error("Cannot start sha256sum for "+path+": "+strerror(status));
  }
  std::string digest;
  char buffer[256];
  ssize_t n;
  do {
    n=read(fd[0],buffer,sizeof(buffer));
    if(n>0 && digest.size()<64)
      digest.append(buffer,std::min<size_t>(size_t(n),64-digest.size()));
  }while(n>0 || (n<0 && errno==EINTR));
  close(fd[0]);
  pid_t finished;
  do {finished=waitpid(child,&status,0);}while(finished<0 && errno==EINTR);
  if (!(n==0 && finished==child && WIFEXITED(status) && WEXITSTATUS(status)==0 &&
       digest.size()==64 && digest.find_first_not_of("0123456789abcdef")==std::string::npos))
    throw std::runtime_error("Cannot verify SHA-256 for "+path);
  if (identity_file_observation(path)!=before)
    throw std::runtime_error("Scientific input changed during checksum: "+path);
  std::lock_guard<std::mutex> hold(lock);
  cached[path]=std::make_pair(before,digest);
  return digest;
}

