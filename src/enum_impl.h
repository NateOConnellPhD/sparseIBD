// Shared body of enum_hw.cpp and enum_generic.cpp; SIBD_NS names the namespace.
template <class E>
static EnumOut sibd_run_one(const SIBD_NS::EnumSpec& S, const std::function<void()>& intr) {
  E en(S);
  en.interrupt = intr;
  en.run();
  EnumOut o;
  const SIBD_NS::EnumResult& R = en.R;
  o.count = R.count; o.level_count = R.level_count; o.best_Q = R.best_Q;
  o.best_t = R.best_t; o.best_b = R.best_b; o.values = R.values; o.designs = R.designs;
  o.canon_calls = R.canon_calls; o.canon_leaves = R.canon_leaves; o.truncated = R.truncated;
  return o;
}

static EnumOut sibd_run(const EnumIn& in) {
  SIBD_NS::EnumSpec S;
  S.rep = in.rep; S.nrep = in.nrep; S.ksz = in.ksz; S.nsize = in.nsize;
  S.repeated_pairs = in.repeated_pairs; S.rho = in.rho; S.zeta = in.zeta;
  S.keep_values = in.keep_values; S.keep_designs = in.keep_designs; S.max_designs = in.max_designs;
  const bool r2 = S.rep.size() == 1 && S.rep[0] == 2;
  if (in.method == 2 || (in.method == 0 && r2)) return sibd_run_one<SIBD_NS::EnumR2>(S, in.interrupt);
  return sibd_run_one<SIBD_NS::EnumB>(S, in.interrupt);
}
