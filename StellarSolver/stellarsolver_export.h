#pragma once

#if defined(_WIN32) || defined(__CYGWIN__)
#ifdef stellarsolver_EXPORTS
#define STELLARSOLVER_API __declspec(dllexport)
#else
// 对于静态库，不需要使用dllimport
#define STELLARSOLVER_API
#endif
#else
#define STELLARSOLVER_API __attribute__((visibility("default")))
#endif
