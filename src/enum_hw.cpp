// Enumerators compiled with the population-count instruction (x86 with GCC). Used
// only when the processor has it (checked at run time in enumerate_rcpp.cpp).
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <functional>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>
#if (defined(__x86_64__) || defined(__i386__)) && defined(__GNUC__) && !defined(__clang__)
#pragma GCC target("popcnt")
#endif
#define SIBD_NS sibd_hw
#include "enum_fast.h"
#include "enum_r2.h"
#include "enum_dispatch.h"
#include "enum_impl.h"

EnumOut sibd_enumerate_hw(const EnumIn& in) { return sibd_run(in); }
