// Enumerators compiled for any processor.
#define SIBD_NS sibd_gen
#include "enum_fast.h"
#include "enum_r2.h"
#include "enum_dispatch.h"
#include "enum_impl.h"

EnumOut sibd_enumerate_generic(const EnumIn& in) { return sibd_run(in); }

std::vector<double> sibd_canonical_form(int N, int J, const uint64_t* tm, const uint64_t* bm, const int* ttype, const int* bclass) {
  return sibd_gen::canonical_form(N, J, tm, bm, ttype, bclass);
}
