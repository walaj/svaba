// threadpool.h
#pragma once

#include <deque>
#include <memory>
#include <mutex>
#include <condition_variable>
#include <thread>
#include <vector>
#include <atomic>
#include <exception>
#include <iostream>
#include <string>

#include "SvabaSharedConfig.h"
#include "SvabaOutputWriter.h"
#include "SvabaOptions.h"
#include "SvabaThreadUnit.h"

// A simple thread safe queue for unique_ptr jobs
template<typename Job>
class WorkQueue {
public:
  void push(std::unique_ptr<Job> job) {
    {
      std::lock_guard lk(mtx_);
      queue_.push_back(std::move(job));
    }
    cv_.notify_one();
  }

  // pop one job; blocks until one is available or a nullptr sentinel is received
  std::unique_ptr<Job> pop() {
    std::unique_lock lk(mtx_);
    cv_.wait(lk, [&]{ return !queue_.empty(); });
    auto job = std::move(queue_.front());
    queue_.pop_front();
    return job;
  }

  // send one nullptr for each worker so they can exit
  void shutdown(size_t numThreads) {
    for(size_t i=0;i<numThreads;++i)
      push(nullptr);
  }

private:
  std::mutex                mtx_;
  std::condition_variable   cv_;
  std::deque<std::unique_ptr<Job>> queue_;
};

// Record a worker thread's fatal error and say so at once; the run goes on
// only long enough for the other workers to stop (see the worker loop below).
inline void workerFailed(SvabaSharedConfig& sc, size_t thread, const std::string& what) {
  const std::string msg = "thread " + std::to_string(thread) + ": " + what;
  sc.fail(msg);
  try {
    sc.logger.log(true, true, "ERROR in worker ", msg, " -- stopping the run");
  } catch (...) {
    std::cerr << "ERROR in worker " << msg << " -- stopping the run" << std::endl;
  }
}

// A fixed-size thread pool that takes Job functors
template<typename WorkItem>
class ThreadPool {
public:
  ThreadPool(SvabaSharedConfig& sc)
    : queue_(), workers_(), flushMutex_(), sc_(sc)
  {

    workers_.reserve(sc.opts.numThreads);
    for(size_t i=0;i<sc.opts.numThreads;++i){

      workers_.emplace_back(
			    [i, this, &flushMutex = this->flushMutex_, &sc = sc_]() mutable {
			      //[=, &flushMutex = this->flushMutex_, &sc_ref = sc_]() mutable {
			      // per-thread setup - each thread gets its own FASTA read and BAM readers
			      // these should not be shared across threads, even if using const functions only

			      // An exception that leaves a thread's function ends the whole
			      // process in std::terminate (abort, outputs cut off mid-write,
			      // no message). Catch it here instead: record the first error
			      // in sc.fail(), let every worker stop taking regions, and let
			      // `svaba run` report it and exit non-zero.
			      try {

				// this also opens the BAMs too in the svabaThreadUnit constructor
				svabaThreadUnit unit(sc, i + 1); // give it the shared_ptr to the master index
				unit.total_count = sc.total_regions_to_process;

				// consume jobs. After a failure anywhere the remaining jobs are
				// taken off the queue and dropped, so the run ends promptly.
				while(auto job = queue_.pop()){
				  if (sc.run_failed.load())
				    continue;
				  (*job)(unit, std::hash<std::thread::id>{}(std::this_thread::get_id()));
				}

				// final flush (skipped after a failure: the run is already
				// lost, and a unit that stopped mid-region is not consistent)
				if (!sc.run_failed.load()) {
				  std::cerr << "...final flush for thread " << unit.threadId << std::endl;
				  sc_.writer.writeUnit(unit, sc_); // this does the flush and mutex in it
				  unit.clear();
				}

			      } catch (const std::exception& e) {
				workerFailed(sc, i + 1, e.what());
			      } catch (...) {
				workerFailed(sc, i + 1, "unknown exception");
			      }
			    });
    }

  }
  
  // submit a new work item
  void submit(std::unique_ptr<WorkItem> job){
    queue_.push(std::move(job));
  }
  
  // tell threads no more work, then join
  void shutdown(){
    queue_.shutdown(workers_.size());
    for(auto &t : workers_) t.join();
  }

private:
  WorkQueue<WorkItem>      queue_;
  std::vector<std::thread> workers_;
  std::mutex               flushMutex_;
  SvabaSharedConfig&       sc_;
};
