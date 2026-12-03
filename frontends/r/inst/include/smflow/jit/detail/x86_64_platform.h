// Platform setup and native JIT availability.

#ifndef SMFLOW_JIT_DETAIL_X86_64_PLATFORM_H
#define SMFLOW_JIT_DETAIL_X86_64_PLATFORM_H

#include <smflow/plugin.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <vector>

#include "../eval.h"
#include "../program.h"

#if defined(__x86_64__) && defined(SM_JIT_AVX2_ATTR) && !defined(SMFLOW_NO_DISPATCH)
#define SMFLOW_HAVE_X86_64_JIT 1
#if defined(_WIN32)
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#else
#include <sys/mman.h>
#include <unistd.h>
#endif
#else
#define SMFLOW_HAVE_X86_64_JIT 0
#endif

#endif  // SMFLOW_JIT_DETAIL_X86_64_PLATFORM_H
