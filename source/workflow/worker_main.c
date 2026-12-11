/* Standalone numerical worker. stdin/stdout are exclusively binary IPC. */
#ifndef _WIN32
#define _POSIX_C_SOURCE 200809L
#endif
#include <workflow/ipc.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#include <psapi.h>
#include <io.h>
#include <fcntl.h>
#ifdef _MSC_VER
#pragma comment(lib, "psapi.lib")
#endif
#else
#include <unistd.h>
#include <sys/resource.h>
#ifdef __linux__
#include <sys/prctl.h>
#include <signal.h>
#include <errno.h>
#endif
#endif
extern const char worker_build_id[];
static double now(void)
{
#ifdef _WIN32
  LARGE_INTEGER t, f;
  QueryPerformanceCounter(&t);
  QueryPerformanceFrequency(&f);
  return (double)t.QuadPart / (double)f.QuadPart;
#else
  struct timespec t;
  clock_gettime(CLOCK_MONOTONIC, &t);
  return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
#endif
}
static void snapshot(worker_meta_t *m)
{
#ifdef _WIN32
  PROCESS_MEMORY_COUNTERS_EX c = {0};
  c.cb = sizeof c;
  m->pid = GetCurrentProcessId();
  if (GetProcessMemoryInfo(GetCurrentProcess(), (PROCESS_MEMORY_COUNTERS *)&c,
			   sizeof c)) {
    m->peak_rss_bytes = c.PeakWorkingSetSize;
    m->rss_bytes = c.WorkingSetSize;
    m->private_bytes = c.PrivateUsage;
  }
#else
  struct rusage r;
  m->pid = (uint64_t)getpid();
  if (!getrusage(RUSAGE_SELF, &r)) {
#ifdef __APPLE__
    m->peak_rss_bytes = (uint64_t)r.ru_maxrss;
#else
    m->peak_rss_bytes = 1024 * (uint64_t)r.ru_maxrss;
#endif
  }
#endif
}
static int write_frame(const unsigned char *p)
{
  return fwrite(p, 1, WORKFLOW_IPC_FRAME_BYTES, stdout) !=
	     WORKFLOW_IPC_FRAME_BYTES ||
	 fflush(stdout) != 0;
}
int main(int argc, char **argv)
{
#ifdef __linux__
  if (argc == 2) {
    char *end = NULL;
    errno = 0;
    long parent = strtol(argv[1], &end, 10);
    if (errno || !end || *end || parent <= 1 ||
	prctl(PR_SET_PDEATHSIG, SIGKILL, 0, 0, 0) || (long)getppid() != parent)
      return 8;
  } else if (argc != 1)
    return 8;
#else
  (void)argv;
  if (argc != 1)
    return 8;
#endif
#ifdef _WIN32
  if (_setmode(_fileno(stdin), _O_BINARY) < 0 ||
      _setmode(_fileno(stdout), _O_BINARY) < 0)
    return 2;
#endif
  unsigned char frame[WORKFLOW_IPC_FRAME_BYTES];
  execution_t *ctx = NULL;
  if (execution_create(WORKFLOW_EXECUTION_CACHE_MAX, &ctx))
    return 3;
  int code = 0;
  if (ipc_hello(frame, worker_build_id) || write_frame(frame)) {
    code = 4;
    goto done;
  }
  for (;;) {
    size_t n = fread(frame, 1, sizeof frame, stdin);
    if (!n && feof(stdin) && !ferror(stdin))
      break;
    execution_task_t task;
    execution_result_t result;
    worker_meta_t meta = {0};
    if (n != sizeof frame || ipc_decode_task(frame, &task)) {
      code = 5;
      break;
    }
    meta.start_clock = now();
    execution_run(ctx, &task, sizeof task, &result, sizeof result);
    meta.end_clock = now();
    snapshot(&meta);
    if (ipc_encode_result(frame, &result, &meta) || write_frame(frame)) {
      code = 6;
      break;
    }
    /* A failed calculation may have modified its cache. Never
		 * continue. */
    if (result.status) {
      code = 7;
      break;
    }
  }
done:
  execution_destroy(&ctx);
  return code;
}
