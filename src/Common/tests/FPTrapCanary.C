// File: Common/tests/FPTrapCanary.C  THE NaN TRAP'S AUDIT PROBE: preloaded into a program, it replaces main by one that makes a NaN.
//
// scripts/audit-fptrap runs EVERY project executable with this library in LD_PRELOAD and expects each to die by the trap.  So the proof is
// about the program itself, as linked, and needs no hook in it.  FPTRAP_CANARY says what to do:
//   main    0/0 on the main thread, instead of the program's own main;
//   thread  0/0 on a thread made there (it copies the mask), instead of the program's own main;
//   load    0/0 while the shared libraries' constructors run, before main and before the handler's backtrace is warmed up;
//   exit    run the program's own main first, then 0/0: nothing in it disarmed the trap on the way.
// Exit status 86 means the NaN was made and nothing happened.
// The void* below are glibc's and pthread's own signatures.
#include <dlfcn.h>
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

using main_t =int(*)(int, char**, char**);
using start_t=int(*)(main_t, int, char**, void(*)(), void(*)(), void(*)(), void*);   // glibc's __libc_start_main

static volatile double zero=0.0, sink;
static main_t programMain=nullptr;

static void* MakeANaN(void* unused) {sink=zero/zero; return unused;}   // pthread_create's signature

__attribute__((constructor)) static void WhileLoading()
{
    const char* mode=getenv("FPTRAP_CANARY");
    if (mode && !strcmp(mode, "load")) {MakeANaN(nullptr); _exit(86);}
}

static int Canary(int argc, char** argv, char** envp)
{
    const char* mode=getenv("FPTRAP_CANARY");
    if (!mode) {fprintf(stderr, "FPTrapCanary: FPTRAP_CANARY is not set\n"); return 87;}
    if (!strcmp(mode, "thread"))
    {
        pthread_t t;
        if (pthread_create(&t, nullptr, MakeANaN, nullptr)) return 87;
        pthread_join(t, nullptr);
        return 86;
    }
    if (!strcmp(mode, "exit"))
    {
        const int r=programMain(argc, argv, envp);
        fflush(nullptr);
        fprintf(stderr, "FPTrapCanary: the program's main returned %d\n", r);
    }
    else if (strcmp(mode, "main")) {fprintf(stderr, "FPTrapCanary: unknown FPTRAP_CANARY\n"); return 87;}
    MakeANaN(nullptr);
    return 86;
}

extern "C" int __libc_start_main(main_t itsMain, int argc, char** argv, void (*init)(), void (*fini)(), void (*rtldFini)(), void* stackEnd)
{
    const start_t next=reinterpret_cast<start_t>(dlsym(RTLD_NEXT, "__libc_start_main"));
    programMain=itsMain;
    return next(Canary, argc, argv, init, fini, rtldFini, stackEnd);
}
