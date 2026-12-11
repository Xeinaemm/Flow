/* Parent-side process management. Each child has two private pipes. */
#ifndef _WIN32
#define _GNU_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif
#include <constants.h>
#include <limits.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <workflow/worker_pool.h>
#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#ifndef _WIN32_WINNT
#define _WIN32_WINNT 0x0A00
#endif
#include <windows.h>
#else
#include <unistd.h>
#include <fcntl.h>
#include <signal.h>
#include <pthread.h>
#include <spawn.h>
#include <sys/wait.h>
#include <errno.h>
#include <stdio.h>
extern char **environ;
#endif
/* Status codes: -1 invalid call, -2 allocation/spawn, -3 handshake,
 * -4 pipe/child exit, -5 invalid reply or identity, -6 unexpected shutdown. */
typedef struct {
#ifdef _WIN32
  HANDLE input, output, process;
#else
  int input, output;
  pid_t process;
#endif
  uint64_t pid, id;
  int32_t kind;
  int busy, ready, started;
  double deadline;
  size_t received;
  unsigned char frame[WORKFLOW_IPC_FRAME_BYTES];
} Lane;
struct worker_pool {
  Lane *lanes;
  size_t count, next;
  int failed;
  unsigned task_timeout;
#ifdef _WIN32
  HANDLE job;
#endif
};
int worker_pool_abi(void) { return WORKER_POOL_ABI; }
static int setting(const char *name, unsigned def, unsigned lo, unsigned hi,
		   unsigned *out)
{
#ifdef _WIN32
  char buffer[32];
  SetLastError(ERROR_SUCCESS);
  DWORD n = GetEnvironmentVariableA(name, buffer, (DWORD)sizeof buffer);
  if (!n && GetLastError() == ERROR_ENVVAR_NOT_FOUND) {
    *out = def;
    return 0;
  }
  if (!n || n >= sizeof buffer)
    return -1;
  const char *s = buffer;
#else
  const char *s = getenv(name);
  if (!s) {
    *out = def;
    return 0;
  }
#endif
  unsigned v = 0;
  if (!*s)
    return -1;
  while (*s) {
    if (*s < '0' || *s > '9' || v > hi / 10)
      return -1;
    v = v * 10 + (unsigned)(*s++ - '0');
    if (v > hi)
      return -1;
  }
  if (v < lo)
    return -1;
  *out = v;
  return 0;
}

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
static void sleep_ms(unsigned ms)
{
#ifdef _WIN32
  Sleep(ms);
#else
  struct timespec delay = {(time_t)(ms / 1000), (long)(ms % 1000) * 1000000L};
  while (nanosleep(&delay, &delay) && errno == EINTR) {
  }
#endif
}
#ifdef _WIN32
static void close_handle(HANDLE *h)
{
  if (*h) {
    CloseHandle(*h);
    *h = NULL;
  }
}
static int launch(Lane *l, const char *path, HANDLE job)
{
  HANDLE child_in = NULL, child_out = NULL;
  SECURITY_ATTRIBUTES sa = {sizeof sa, NULL, TRUE};
  PROCESS_INFORMATION pi = {0};
  STARTUPINFOEXW si = {0};
  SIZE_T bytes = 0;
  wchar_t *wide = NULL, *command = NULL;
  int ok = 0, initialized = 0;
  int count =
      MultiByteToWideChar(CP_UTF8, MB_ERR_INVALID_CHARS, path, -1, NULL, 0);
  if (!count)
    goto done;
  wide = calloc((size_t)count, sizeof *wide);
  if (!wide || !MultiByteToWideChar(CP_UTF8, MB_ERR_INVALID_CHARS, path, -1,
				    wide, count))
    goto done;
  /* Supply a mutable quoted argv[0], including paths containing spaces.
	 */
  command = calloc((size_t)count + 2, sizeof *command);
  if (!command)
    goto done;
  command[0] = L'"';
  memcpy(command + 1, wide, ((size_t)count - 1) * sizeof *wide);
  command[count] = L'"';
  if (!CreatePipe(&child_in, &l->input, &sa, WORKFLOW_PIPE_BUFFER_BYTES) ||
      !CreatePipe(&l->output, &child_out, &sa, WORKFLOW_PIPE_BUFFER_BYTES))
    goto done;
  if (!SetHandleInformation(l->input, HANDLE_FLAG_INHERIT, 0) ||
      !SetHandleInformation(l->output, HANDLE_FLAG_INHERIT, 0))
    goto done;
  si.StartupInfo.cb = sizeof si;
  si.StartupInfo.dwFlags = STARTF_USESTDHANDLES;
  si.StartupInfo.hStdInput = child_in;
  si.StartupInfo.hStdOutput = child_out;
  /* Unexpected CRT stderr output invalidates the binary stream, never a
	 * log file. */
  si.StartupInfo.hStdError = child_out;
  InitializeProcThreadAttributeList(NULL, 2, 0, &bytes);
  if (!bytes)
    goto done;
  si.lpAttributeList = malloc(bytes);
  if (!si.lpAttributeList ||
      !InitializeProcThreadAttributeList(si.lpAttributeList, 2, 0, &bytes))
    goto done;
  initialized = 1;
  HANDLE allowed[2] = {child_in, child_out};
  if (!UpdateProcThreadAttribute(si.lpAttributeList, 0,
				 PROC_THREAD_ATTRIBUTE_HANDLE_LIST, allowed,
				 sizeof allowed, NULL, NULL))
    goto done;
  /* Windows 10+ assigns the job atomically at process creation. */
  if (!UpdateProcThreadAttribute(si.lpAttributeList, 0,
				 PROC_THREAD_ATTRIBUTE_JOB_LIST, &job,
				 sizeof job, NULL, NULL))
    goto done;
  if (!CreateProcessW(wide, command, NULL, NULL, TRUE,
		      EXTENDED_STARTUPINFO_PRESENT | CREATE_NO_WINDOW |
			  BELOW_NORMAL_PRIORITY_CLASS,
		      NULL, NULL, &si.StartupInfo, &pi))
    goto done;
  l->process = pi.hProcess;
  l->pid = pi.dwProcessId;
  CloseHandle(pi.hThread);
  ok = 1;
done:
  if (initialized)
    DeleteProcThreadAttributeList(si.lpAttributeList);
  free(si.lpAttributeList);
  free(command);
  free(wide);
  close_handle(&child_in);
  close_handle(&child_out);
  if (!ok) {
    close_handle(&l->input);
    close_handle(&l->output);
  }
  return ok ? 0 : -2;
}
static int write_task(Lane *l, const unsigned char *p)
{
  size_t off = 0;
  while (off < WORKFLOW_IPC_FRAME_BYTES) {
    DWORD n = 0;
    if (!WriteFile(l->input, p + off, (DWORD)(WORKFLOW_IPC_FRAME_BYTES - off),
		   &n, NULL) ||
	!n)
      return -4;
    off += n;
  }
  return 0;
}
static int read_frame(Lane *l)
{
  DWORD available = 0, n = 0;
  if (!PeekNamedPipe(l->output, NULL, 0, NULL, &available, NULL))
    return -4;
  if (available) {
    DWORD want = (DWORD)(WORKFLOW_IPC_FRAME_BYTES - l->received);
    if (want > available)
      want = available;
    if (!ReadFile(l->output, l->frame + l->received, want, &n, NULL) || !n)
      return -4;
    l->received += n;
  }
  if (l->received == WORKFLOW_IPC_FRAME_BYTES)
    return 1;
  if (WaitForSingleObject(l->process, 0) == WAIT_OBJECT_0 && !available)
    return -4;
  return 0;
}
static void close_input(Lane *l) { close_handle(&l->input); }
static void terminate(Lane *l)
{
  if (l->process)
    TerminateProcess(l->process, WORKFLOW_FORCE_EXIT_CODE);
}
/* 0 clean exit, 1 abnormal exit, 2 termination not confirmed. */
static int reap(Lane *l, int abort, double deadline)
{
  int bad = 0;
  if (l->process) {
    double remaining = deadline - now();
    DWORD wait_ms = remaining > 0 ? (DWORD)(remaining * 1000) : 0;
    DWORD status = WaitForSingleObject(l->process, wait_ms);
    if (status != WAIT_OBJECT_0) {
      terminate(l);
      status = WaitForSingleObject(l->process, 0);
      bad = status == WAIT_OBJECT_0 ? 1 : 2;
    } else {
      DWORD code = 0;
      if (!GetExitCodeProcess(l->process, &code) || (code && !abort))
	bad = 1;
    }
  }
  close_handle(&l->process);
  close_handle(&l->output);
  return bad;
}

#else
static void close_fd(int *fd)
{
  if (*fd >= 0) {
    close(*fd);
    *fd = -1;
  }
}
static int private_pipe(int p[2])
{
  if (pipe(p))
    return -1;
  for (int i = 0; i < 2; ++i) {
    /* Keep descriptors above the standard streams even if those are
		 * closed. */
    if (p[i] < 3) {
      int f = fcntl(p[i], F_DUPFD_CLOEXEC, 3);
      close(p[i]);
      p[i] = f;
    }
    if (p[i] < 0 || fcntl(p[i], F_SETFD, FD_CLOEXEC) < 0) {
      close_fd(&p[0]);
      close_fd(&p[1]);
      return -1;
    }
  }
  return 0;
}
static int launch(Lane *l, const char *path)
{
  int in[2] = {-1, -1}, out[2] = {-1, -1}, ok = 0, initialized = 0;
  posix_spawn_file_actions_t actions;
  if (private_pipe(in) || private_pipe(out))
    goto done;
  if (fcntl(out[0], F_SETFL, O_NONBLOCK) < 0)
    goto done;
  if (posix_spawn_file_actions_init(&actions))
    goto done;
  initialized = 1;
  if (posix_spawn_file_actions_adddup2(&actions, in[0], STDIN_FILENO) ||
      posix_spawn_file_actions_adddup2(&actions, out[1], STDOUT_FILENO) ||
      posix_spawn_file_actions_adddup2(&actions, out[1], STDERR_FILENO))
    goto done;
#if defined(__GLIBC__) && defined(__GLIBC_PREREQ)
#if __GLIBC_PREREQ(2, 34)
  if (posix_spawn_file_actions_addclosefrom_np(&actions, 3))
    goto done;
#endif
#endif
#ifdef __linux__
  char parent[32];
  if (snprintf(parent, sizeof parent, "%ld", (long)getpid()) <= 0)
    goto done;
  char *argv[] = {(char *)path, parent, NULL};
#else
  char *argv[] = {(char *)path, NULL};
#endif
  if (posix_spawn(&l->process, path, &actions, NULL, argv, environ)) {
    l->process = 0;
    goto done;
  }
  l->pid = (uint64_t)l->process;
  l->input = in[1];
  in[1] = -1;
  l->output = out[0];
  out[0] = -1;
  ok = 1;
done:
  if (initialized)
    posix_spawn_file_actions_destroy(&actions);
  close_fd(&in[0]);
  close_fd(&in[1]);
  close_fd(&out[0]);
  close_fd(&out[1]);
  return ok ? 0 : -2;
}
static int write_task(Lane *l, const unsigned char *p)
{
  /* Do not install a process-global signal handler in a library. Block
	 * and consume only the SIGPIPE generated by this call, preserving old
	 * state. */
  sigset_t mask, old, pending;
  sigemptyset(&mask);
  sigaddset(&mask, SIGPIPE);
  if (pthread_sigmask(SIG_BLOCK, &mask, &old))
    return -4;
  if (sigpending(&pending)) {
    pthread_sigmask(SIG_SETMASK, &old, NULL);
    return -4;
  }
  int prior = sigismember(&pending, SIGPIPE), error = 0;
  size_t off = 0;
  while (off < WORKFLOW_IPC_FRAME_BYTES) {
    ssize_t n = write(l->input, p + off, WORKFLOW_IPC_FRAME_BYTES - off);
    if (n < 0 && errno == EINTR)
      continue;
    if (n <= 0) {
      error = 1;
      break;
    }
    off += (size_t)n;
  }
  if (!prior && !sigpending(&pending) && sigismember(&pending, SIGPIPE) == 1) {
    int sig;
    sigwait(&mask, &sig);
  }
  pthread_sigmask(SIG_SETMASK, &old, NULL);
  return error ? -4 : 0;
}
static int read_frame(Lane *l)
{
  while (l->received < WORKFLOW_IPC_FRAME_BYTES) {
    ssize_t n = read(l->output, l->frame + l->received,
		     WORKFLOW_IPC_FRAME_BYTES - l->received);
    if (n < 0 && errno == EINTR)
      continue;
    if (n < 0 && (errno == EAGAIN || errno == EWOULDBLOCK))
      return 0;
    if (n <= 0)
      return -4;
    l->received += (size_t)n;
  }
  return 1;
}
static void close_input(Lane *l) { close_fd(&l->input); }
static void terminate(Lane *l)
{
  if (l->process > 0)
    kill(l->process, SIGKILL);
}
static int reap(Lane *l, int abort, double deadline)
{
  int bad = 0;
  if (l->process > 0) {
    int status = 0;
    pid_t r = 0;
    do {
      r = waitpid(l->process, &status, WNOHANG);
      if (r < 0 && errno == EINTR)
	r = 0;
      if (!r && now() < deadline)
	sleep_ms(1);
    } while (!r && now() < deadline);
    if (!r) {
      terminate(l);
      bad = 2;
    } else if (r < 0 || (!abort && (!WIFEXITED(status) || WEXITSTATUS(status))))
      bad = 1;
    l->process = 0;
  }
  close_fd(&l->output);
  return bad;
}

#endif
int worker_pool_destroy(worker_pool **owner, int abort)
{
  if (!owner || !*owner)
    return 0;
  worker_pool *p = *owner;
  int bad = 0;
  for (size_t i = 0; i < p->count; ++i)
    if (p->lanes[i].busy)
      abort = 1;
  for (size_t i = 0; i < p->count; ++i) {
    close_input(&p->lanes[i]);
    if (abort)
      terminate(&p->lanes[i]);
  }
  /* Shared deadlines, not N times an unbounded wait. Idle workers get
	 * a brief EOF grace period; then kill only this pool's processes. */
  double grace = now() + 2.;
  if (!abort) {
    for (size_t i = 0; i < p->count; ++i) {
#ifdef _WIN32
      HANDLE h = p->lanes[i].process;
      double remaining = grace - now();
      if (h && WaitForSingleObject(h, remaining > 0 ? (DWORD)(1000 * remaining)
						    : 0) != WAIT_OBJECT_0)
	bad = 1;
#else
      /* Do not reap yet; keep PID ownership until final
			 * collection. EOF usually exits immediately, so check
			 * via waitid WNOWAIT. */
      pid_t pid = p->lanes[i].process;
      if (pid > 0) {
	siginfo_t info;
	do {
	  memset(&info, 0, sizeof info);
	  if (waitid(P_PID, (id_t)pid, &info, WEXITED | WNOHANG | WNOWAIT)) {
	    bad = 1;
	    break;
	  }
	  if (info.si_pid || now() >= grace)
	    break;
	  sleep_ms(1);
	} while (1);
	if (!info.si_pid)
	  bad = 1;
      }
#endif
    }
  }
  if (bad)
    for (size_t i = 0; i < p->count; ++i)
      terminate(&p->lanes[i]);
  double deadline = now() + 3.;
  for (size_t i = 0; i < p->count; ++i) {
    int r = reap(&p->lanes[i], abort, deadline);
    if (r > bad)
      bad = r;
  }
#ifdef _WIN32
  close_handle(&p->job);
#endif
  free(p->lanes);
  free(p);
  *owner = NULL;
  return bad == 2 || (bad && !abort) ? -6 : 0;
}
int worker_pool_create(const char *path, const char *id, size_t n,
		       worker_pool **out)
{
  if (!out)
    return -1;
  *out = NULL;
  if (!path || !*path || !id || strlen(id) != WORKFLOW_IPC_BUILD_ID_BYTES ||
      !n || n > SIZE_MAX / sizeof(Lane))
    return -1;
  unsigned timeout;
  if (n > (size_t)policy_constants.resource.workers ||
      setting("TASK_TIMEOUT", (unsigned)policy_constants.resource.timeout, 1,
	      INT_MAX, &timeout))
    return -9;
  worker_pool *p = calloc(1, sizeof *p);
  if (!p)
    return -2;
  p->task_timeout = timeout;
  p->lanes = calloc(n, sizeof(Lane));
  if (!p->lanes) {
    free(p);
    return -2;
  }
  p->count = n;
#ifndef _WIN32
  for (size_t i = 0; i < n; ++i)
    p->lanes[i].input = p->lanes[i].output = -1;
#endif
#ifdef _WIN32
  p->job = CreateJobObjectW(NULL, NULL);
  JOBOBJECT_EXTENDED_LIMIT_INFORMATION limit = {0}, actual = {0};
  limit.BasicLimitInformation.LimitFlags = JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE |
					   JOB_OBJECT_LIMIT_ACTIVE_PROCESS |
					   JOB_OBJECT_LIMIT_PRIORITY_CLASS;
  limit.BasicLimitInformation.ActiveProcessLimit = (DWORD)n;
  limit.BasicLimitInformation.PriorityClass = BELOW_NORMAL_PRIORITY_CLASS;
  if (!p->job ||
      !SetInformationJobObject(p->job, JobObjectExtendedLimitInformation,
			       &limit, sizeof limit) ||
      !QueryInformationJobObject(p->job, JobObjectExtendedLimitInformation,
				 &actual, sizeof actual, NULL) ||
      (actual.BasicLimitInformation.LimitFlags &
       limit.BasicLimitInformation.LimitFlags) !=
	  limit.BasicLimitInformation.LimitFlags ||
      actual.BasicLimitInformation.ActiveProcessLimit != n ||
      actual.BasicLimitInformation.PriorityClass !=
	  BELOW_NORMAL_PRIORITY_CLASS) {
    worker_pool_destroy(&p, 1);
    return -9;
  }
  for (size_t i = 0; i < n; ++i) {
    if (i)
      sleep_ms(50);
    if (launch(&p->lanes[i], path, p->job)) {
      worker_pool_destroy(&p, 1);
      return -2;
    }
    BOOL member = FALSE;
    if (!IsProcessInJob(p->lanes[i].process, p->job, &member) || !member) {
      worker_pool_destroy(&p, 1);
      return -9;
    }
  }
#else
  /* POSIX has no aggregate resource quota; worker count and Linux
	 * parent-death protection still apply. */
  for (size_t i = 0; i < n; ++i) {
    if (i)
      sleep_ms(50);
    if (launch(&p->lanes[i], path)) {
      worker_pool_destroy(&p, 1);
      return -2;
    }
  }
#endif
  double until = now() + 30.;
  size_t ready = 0;
  while (ready < n) {
    for (size_t i = 0; i < n; ++i) {
      Lane *l = &p->lanes[i];
      if (l->ready)
	continue;
      int r = read_frame(l);
      if (r < 0 || (r == 1 && ipc_check_hello(l->frame, id))) {
	worker_pool_destroy(&p, 1);
	return -3;
      }
      if (r == 1) {
	l->ready = 1;
	l->received = 0;
	++ready;
      }
    }
    if (ready == n)
      break;
    if (now() >= until) {
      worker_pool_destroy(&p, 1);
      return -3;
    }
    sleep_ms(1);
  }
  *out = p;
  return 0;
}
uint64_t worker_pool_pid(const worker_pool *p, size_t lane)
{
  return p && lane < p->count ? p->lanes[lane].pid : 0;
}
int worker_pool_send(worker_pool *p, size_t lane, const execution_task_t *t,
		     size_t size)
{
  if (!p || p->failed || lane >= p->count || !t || size != sizeof *t ||
      p->lanes[lane].busy)
    return -1;
  Lane *l = &p->lanes[lane];
  unsigned char frame[WORKFLOW_IPC_FRAME_BYTES];
  if (ipc_encode_task(frame, t))
    return -1;
  if (!l->started) {
    l->started = 1;
    if (lane)
      sleep_ms(100);
  }
  if (write_task(l, frame)) {
    p->failed = 1;
    return -4;
  }
  l->id = t->task_id;
  l->kind = t->kind;
  l->busy = 1;
  l->deadline = now() + (double)p->task_timeout;
  return 0;
}
int worker_pool_poll(worker_pool *p, unsigned timeout, size_t *lane,
		     execution_result_t *r, size_t rs, worker_meta_t *m,
		     size_t ms)
{
  if (!p || p->failed || !lane || !r || !m || rs != sizeof *r ||
      ms != sizeof *m)
    return -1;
  double until = now() + .001 * (double)timeout;
  do {
    for (size_t j = 0; j < p->count; ++j) {
      size_t i = (p->next + j) % p->count;
      Lane *l = &p->lanes[i];
      if (!l->busy)
	continue;
      int status = read_frame(l);
      if (status < 0) {
	p->failed = 1;
	return -4;
      }
      if (!status) {
	if (now() >= l->deadline) {
	  p->failed = 1;
	  return -10;
	}
	continue;
      }
      if (ipc_decode_result(l->frame, r, m) || r->task_id != l->id ||
	  r->kind != l->kind || m->pid != l->pid) {
	p->failed = 1;
	return -5;
      }
      *lane = i;
      l->received = 0;
      l->busy = 0;
      p->next = (i + 1) % p->count;
      if (r->status)
	p->failed = 1;
      return 1;
    }
    if (now() >= until)
      break;
    sleep_ms(1);
  } while (1);
  return 0;
}
