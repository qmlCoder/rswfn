/*
 * Windows/MSVC shims for symbols referenced by the c2rust-generated libxc code.
 *
 * The generated code assumes a POSIX libc environment:
 *   - stderr / fprintf / printf / sprintf / sscanf (stdio; MSVC symbols live
 *     in legacy_stdio_definitions.lib, but `stderr` itself is a macro there)
 *   - strcasecmp / strncasecmp (POSIX; MSVC has _stricmp / _strnicmp)
 *   - backtrace / backtrace_symbols_fd (execinfo.h, not available on MSVC)
 *
 * Only compiled on Windows; see build.rs.
 */
#ifdef _WIN32
#include <stdio.h>
#include <string.h>

/* UCRT internal that returns the real stdio streams. */
FILE *__acrt_iob_func(unsigned index);

#undef stderr
FILE *stderr = NULL;

static void __cdecl c2rust_init_stderr(void) {
    stderr = __acrt_iob_func(2);
}

#pragma section(".CRT$XCU", read)
__declspec(allocate(".CRT$XCU")) void (__cdecl *p_c2rust_init_stderr)(void) = c2rust_init_stderr;

int strcasecmp(const char *a, const char *b) {
    return _stricmp(a, b);
}

int strncasecmp(const char *a, const char *b, size_t n) {
    return _strnicmp(a, b, n);
}

int backtrace(void **buffer, int size) {
    (void)buffer;
    (void)size;
    return 0;
}

void backtrace_symbols_fd(void *const *buffer, int size, int fd) {
    (void)buffer;
    (void)size;
    (void)fd;
}
#endif
