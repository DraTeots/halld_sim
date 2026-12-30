// All-AI phase 6 (AA-U-150 answer A, AA-D-207): fixed corrections that bring simulated lead-glass and crystal hits to
// real data, applied in mcsmear to simulated hits only, before the merger adds the real noise hits.
// Off unless AA_SIM2DATA=1; then every parameter below must be given, else the program stops.
//   AA_S2D_FCAL_DATA, AA_S2D_FCAL_MC   FCAL/shower_calib_piecewise of the data and of the simulation variation:
//                                      cutoff_energy,linfit_slope,linfit_intercept,expfit_param1,expfit_param2,expfit_param3
//   AA_S2D_ECAL_DATA, AA_S2D_ECAL_MC   ECAL/E_correction_parms1: p1,p2,p3,p4
//   AA_S2D_FCAL_SMIN, AA_S2D_ECAL_SMIN hit sum (GeV) below which the factor stays at its value there
//   AA_S2D_FCAL_HALF, AA_S2D_ECAL_HALF half width n of the neighbourhood in blocks ((2n+1) x (2n+1); 7 x 7 below reads so)
//   AA_S2D_FCAL_T, AA_S2D_ECAL_T       time curve "E:dt,E:dt,..." (GeV, ns; added to the simulated block time; linear in
//                                      log E between the points, flat outside)
// Energy (7 x 7 stands for the neighbourhood given by HALF): per event S(block) = sum of simulated block energies in the 7 x 7 blocks around it; the shower's hit sum for a
// block is the largest S in its 7 x 7 neighbourhood; the block is scaled by S_data / S, where S_data solves
// correction_data(S_data) = correction_simulation(S) (the collaboration's own two shower-energy functions).
#ifndef AA_SIM2DATA_H
#define AA_SIM2DATA_H
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>
namespace aa_s2d {
inline std::vector<double> nums(const char *name) {
  std::vector<double> v; const char *e = getenv(name); if (!e) return v;
  std::string s(e); for (char &c : s) if (c == ',' || c == ':') c = ' ';
  std::istringstream is(s); double x; while (is >> x) v.push_back(x); return v;
}
inline bool on() {
  static int v = -1;
  if (v < 0) { const char *e = getenv("AA_SIM2DATA"); v = (e && std::string(e) == "1") ? 1 : 0; std::cout << "AA_SIM2DATA " << (v ? "on" : "off") << std::endl; }
  return v == 1;
}
struct Det { int kind; std::vector<double> d, m, t; double smin; long half; };   // kind 0 lead glass, 1 crystals
inline Det load(int kind) {
  Det x; x.kind = kind; const char *n = kind == 0 ? "FCAL" : "ECAL"; size_t want = kind == 0 ? 6 : 4;
  x.d = nums((std::string("AA_S2D_") + n + "_DATA").c_str()); x.m = nums((std::string("AA_S2D_") + n + "_MC").c_str()); x.t = nums((std::string("AA_S2D_") + n + "_T").c_str());
  std::vector<double> sm = nums((std::string("AA_S2D_") + n + "_SMIN").c_str()); x.smin = sm.size() == 1 ? sm[0] : -1;
  std::vector<double> hf = nums((std::string("AA_S2D_") + n + "_HALF").c_str()); x.half = hf.size() == 1 ? (long)hf[0] : -1;
  if (x.d.size() != want || x.m.size() != want || x.t.size() < 2 || x.t.size() % 2 || x.smin < 0 || x.half < 0 || x.half > 5) { std::cerr << "AA_SIM2DATA: parameters of " << n << " missing or malformed" << std::endl; exit(3); }
  std::cout << "AA_SIM2DATA " << n << " data"; for (double v : x.d) std::cout << " " << v; std::cout << " | mc"; for (double v : x.m) std::cout << " " << v;
  std::cout << " | smin " << x.smin << " | half " << x.half << " | time"; for (double v : x.t) std::cout << " " << v; std::cout << std::endl; return x;
}
inline const Det &fcal() { static Det x = load(0); return x; }
inline const Det &ecal() { static Det x = load(1); return x; }
// the collaboration's shower energy from the hit sum x (DFCALShower_factory method I; DECALShower_factory::GetCorrectedEnergy1)
inline double corrected(int kind, const std::vector<double> &p, double x) {
  if (kind == 0) { if (x <= p[0]) return x / (p[1] * x + p[2]); return x / (p[3] - exp(-p[4] * x + p[5])); }
  if (x > 0.15) return p[0] * x + p[1] * sqrt(x) + p[2] / x + p[3] / x / x;
  if (x > 0.05) { double pw = pow(x / 0.0364548, 2.72648); return 1.09411 * (1.09297 - exp(-pw)) * x; }
  return x;
}
inline double factor(const Det &det, double S) {
  double x = S;
  if (det.kind == 1) { if (x <= 0.15) return 1.0; }      // crystals: one hard-coded branch for both sides below 0.15 GeV
  if (x < det.smin) x = det.smin;                        // below smin the factor of smin (AA-D-208: the two functions are confirmed by the pi0 peak only above it)
  double target = corrected(det.kind, det.m, x), lo = det.kind == 1 ? std::max(0.150001, 0.5 * x) : 0.5 * x, hi = 1.5 * x;
  double glo = corrected(det.kind, det.d, lo) - target, ghi = corrected(det.kind, det.d, hi) - target;
  if (!(glo * ghi < 0)) return 1.0;
  for (int i = 0; i < 60; i++) { double mid = 0.5 * (lo + hi), g = corrected(det.kind, det.d, mid) - target; if (g * glo < 0) hi = mid; else { lo = mid; glo = g; } }
  return 0.5 * (lo + hi) / x;
}
inline double tshift(const Det &det, double E) {
  const std::vector<double> &t = det.t; size_t n = t.size() / 2;
  if (!(E > 0) || E <= t[0]) return t[1];
  if (E >= t[2 * n - 2]) return t[2 * n - 1];
  for (size_t i = 0; i + 1 < n; i++) if (E < t[2 * i + 2]) { double f = log(E / t[2 * i]) / log(t[2 * i + 2] / t[2 * i]); return t[2 * i + 1] + f * (t[2 * i + 3] - t[2 * i + 1]); }
  return t[2 * n - 1];
}
// e: simulated energy per block, key row * 1000 + column -> out: factor per block
inline void factors(const std::map<long, double> &e, const Det &det, std::map<long, double> &out) {
  std::map<long, double> S;
  for (const auto &b : e) { long r = b.first / 1000, c = b.first % 1000; double s = 0;
    for (long dr = -det.half; dr <= det.half; dr++) for (long dc = -det.half; dc <= det.half; dc++) { if (r + dr < 0 || c + dc < 0 || c + dc > 999) continue; auto it = e.find((r + dr) * 1000 + c + dc); if (it != e.end()) s += it->second; }
    S[b.first] = s; }
  for (const auto &b : e) { long r = b.first / 1000, c = b.first % 1000; double s = 0;
    for (long dr = -det.half; dr <= det.half; dr++) for (long dc = -det.half; dc <= det.half; dc++) { if (r + dr < 0 || c + dc < 0 || c + dc > 999) continue; auto it = S.find((r + dr) * 1000 + c + dc); if (it != S.end() && it->second > s) s = it->second; }
    out[b.first] = factor(det, s); }
}
}
#endif
