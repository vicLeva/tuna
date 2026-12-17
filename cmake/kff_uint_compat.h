// Forced into kff_io.cpp on Apple targets (see CMakeLists.txt).
// kff-cpp-api uses `uint`, a non-standard typedef that glibc always provides
// but the macOS SDK hides in some configurations. C++ allows a typedef to be
// redeclared as the same type, so this is harmless where <sys/types.h>
// already defines it as unsigned int.
// Remove once https://github.com/Kmer-File-Format/kff-cpp-api/issues/25 is fixed.
#pragma once
typedef unsigned int uint;
