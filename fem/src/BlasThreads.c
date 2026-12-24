/*****************************************************************************/
/*
 *  Elmer, A Finite Element Software for Multiphysical Problems
 *
 *  Copyright 1st April 1995 - , CSC - IT Center for Science Ltd., Finland
 *
 *  This library is free software; you can redistribute it and/or
 *  modify it under the terms of the GNU Lesser General Public
 *  License as published by the Free Software Foundation; either
 *  version 2.1 of the License, or (at your option) any later version.
 *
 *  This library is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 *  Lesser General Public License for more details.
 *
 *  You should have received a copy of the GNU Lesser General Public
 *  License along with this library (in file ../LGPL-2.1); if not, write
 *  to the Free Software Foundation, Inc., 51 Franklin Street,
 *  Fifth Floor, Boston, MA  02110-1301  USA
 *
 *****************************************************************************/

/* Limits the threads of OpenBLAS.
 *
 * OpenBLAS built with its own threads starts one per processor and knows
 * nothing of OMP_NUM_THREADS or of the other MPI tasks on the computer. Its
 * control functions are looked up in the running program, so Elmer needs no
 * particular BLAS to build or to start. */

#ifndef _GNU_SOURCE
#define _GNU_SOURCE   /* RTLD_DEFAULT */
#endif

#include <stdlib.h>

#ifdef _WIN32
#include <windows.h>
#else
#include <dlfcn.h>
#endif

typedef void (*generic_fn)(void);
typedef int (*get_fn)(void);
typedef void (*set_fn)(int);

static generic_fn find_function(const char *name)
{
#ifdef _WIN32
  /* Windows has no global symbol search: ask each module of the process.
   * The K32 name is in kernel32 since Windows 7, so psapi is not needed. */
  typedef BOOL (WINAPI *enum_fn)(HANDLE, HMODULE *, DWORD, LPDWORD);
  HMODULE k32 = GetModuleHandleA("kernel32.dll"), mods[512];
  enum_fn enum_modules = k32
      ? (enum_fn) (generic_fn) GetProcAddress(k32, "K32EnumProcessModules") : NULL;
  DWORD needed = 0, count, i;

  if (!enum_modules ||
      !enum_modules(GetCurrentProcess(), mods, sizeof(mods), &needed)) return NULL;
  count = needed / sizeof(HMODULE);
  if (count > 512) count = 512;
  for (i = 0; i < count; i++) {
    generic_fn f = (generic_fn) GetProcAddress(mods[i], name);
    if (f) return f;
  }
  return NULL;
#else
  /* ISO C does not convert object pointers to function pointers. */
  union { void *p; generic_fn f; } u;
  u.p = dlsym(RTLD_DEFAULT, name);
  return u.f;
#endif
}

/* Let OpenBLAS use n threads. Returns the previous number, to be given back
 * later, or 0 if nothing was changed: another BLAS, an OpenBLAS without
 * threads or with OpenMP (which follows omp_set_num_threads), or a number
 * that the user has chosen with the variables of OpenBLAS. */
int elmer_set_blas_threads(int n)
{
  static int known = 0;
  static get_fn get_threads;
  static set_fn set_threads;
  int previous;

  if (!known) {
    get_fn parallel = (get_fn) find_function("openblas_get_parallel");
    const char *user = getenv("OPENBLAS_NUM_THREADS");
    if (!user || !*user) user = getenv("GOTO_NUM_THREADS");

    /* openblas_get_parallel: 0 = serial, 1 = own threads, 2 = OpenMP */
    if (parallel && parallel() == 1 && !(user && *user)) {
      get_threads = (get_fn) find_function("openblas_get_num_threads");
      set_threads = (set_fn) find_function("openblas_set_num_threads");
    }
    known = 1;
  }

  if (n < 1 || !get_threads || !set_threads) return 0;
  previous = get_threads();
  if (previous == n) return 0;
  set_threads(n);
  return previous;
}
