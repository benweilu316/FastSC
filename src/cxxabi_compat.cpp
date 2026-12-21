// Portable ABI shim for Linux GCC >= 14:
// GCC 14+ emits calls to __cxa_call_terminate (CXXABI_1.3.15) on noexcept
// exception unwind paths, which breaks dlopen on hosts/RStudio sessions that
// preload an older libstdc++.so.6 (e.g. <= 6.0.30). Wrapping it with the exact
// pre-GCC-14 two-call sequence (__cxa_begin_catch + std::terminate) removes the
// CXXABI_1.3.15 version requirement while keeping standard dynamic libstdc++.
#if defined(__linux__) && defined(__GNUC__) && !defined(__clang__) && (__GNUC__ >= 14)
#include <exception>
extern "C" void* __cxa_begin_catch(void*) noexcept;
extern "C" [[noreturn]] void __wrap___cxa_call_terminate(void* ue_header) noexcept {
  __cxa_begin_catch(ue_header);
  std::terminate();
}
#endif
