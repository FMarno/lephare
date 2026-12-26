#pragma once

namespace {
inline oneElVector to_aos(const std::vector<double>& l,
                          const std::vector<double>& v) {
  oneElVector r(l.size(), oneElLambda(0, 0));
  for (size_t i = 0; i != l.size(); ++i) {
    r[i].lamb = l[i];
    r[i].val = v[i];
  }
  return r;
}

inline void free_warning_integrateSED(std::vector<double>& flux_lamb,
                                      std::vector<double>& flux_val, double red,
                                      const vector<flt>& filters) {
  for (const auto& filter : filters) {
    if (flux_lamb[0] * (1. + red) > filter.lmin()) {
      // Put the extreme value at 0, in order to define the SED in the blue
      // part
      flux_lamb.emplace(flux_lamb.begin(), 0);
      flux_val.emplace(flux_val.begin(), 0);
    }

    if (flux_lamb.back() * (1. + red) < filter.lmax()) {
      // Put the extreme value at lambda=1e8 and flux=0, in order to define
      // the SED in the red part This is a linear extrapolation from the last
      // point defined in the SED. The extrapolation should be done in the
      // template itself, with a physical meaning. Need to avoid such
      // situation.
      flux_lamb.emplace_back(1.e8 * (1. + red));
      flux_val.emplace_back(0);
    }
  }
}

inline double free_trapzd(double const* flux_lamb, double const* flux_val,
                          size_t flux_n) {
  if (flux_n == 0) return 0.0;
  double s = 0.0;
  for (size_t k = 0; k < flux_n - 1; k++) {
    s += (flux_val[k + 1] + flux_val[k]) * 0.5 *
         (flux_lamb[k + 1] - flux_lamb[k]);
  }
  return s;
}

inline void free_apply_extinction(double const* flux_lamb, double* flux_val,
                                  size_t flux_n, double const* ext_lamb,
                                  double const* ext_val, size_t ext_n,
                                  const double ebv) {
  // No need to lose time if E(b-V)~0
  if (std::abs(ebv) <= 1.e-20) return;
  // if empty spectrum return
  if (flux_n == 0) return;

  // the extinction is the (x,y) curve
  //
  // interpolate the extinction curve at the position of the SED lambdas
  // extrapolations set to 0 so that the exponent in the for loop is 1
  InterpolateCursor newext_cursor(ext_lamb, ext_n, ext_val, flux_lamb, flux_n,
                                  0);

  for (size_t k = 0; k < flux_n; ++k) {
    double ext_val = newext_cursor.next();
    // Change the value of the flux according to the dust extinction
    flux_val[k] *= pow(10., -0.4 * ebv * ext_val);
  }
}

/*
  product of the sed with the opacity of the IGM
  only for galaxies and QSO
*/
inline void free_applyOpa(double const* flux_lamb, double* flux_val,
                          size_t flux_n, double red,
                          const vector<opa>& opaAll) {
  // Select the right opacity file according to the redshift of the source
  // Do not use simply 0.1 -> need to have the same as the fortran version and
  // some rounding problem (e.g. z=0.15 with step=0.01)
  int ind = lround(red / 0.100000000000001);
  // In lepharedir/opa/ there are opacity files up to z=8 (file #80),
  // use the last one (transmission=0 at all lambda<1216) also when z>8
  if (ind > 80) {
    ind = 80;
  } else if (ind < 0) {
    ind = 0;
  }
  auto opa = opaAll[ind];

  // No need to do anything above the high limit of the intergalactic
  // attenuation curves
  auto limit = std::distance(
      flux_lamb, lower_bound(flux_lamb, flux_lamb + flux_n, 1215.67));

  // the opacity is the (x,y) curve
  auto [x, y] = to_tuple(opa.lamb_opa);
  // interpolate the opacity curve at the position of the SED lambdas
  // extrapolations set to 1 so that the input spectrum is left untouched
  // by multiplication
  InterpolateCursor newopa_cursor(x.data(), x.size(), y.data(), flux_lamb,
                                  limit, 1);

  // directly modify the lamb_fluxes values for lambda<1215.67
  for (size_t k = 0; k != limit; ++k) {
    flux_val[k] *= newopa_cursor.next();
  }
}

inline void free_redshift(double* flux_lamb, double* flux_val, size_t flux_n,
                          double red) {
  double* end = flux_lamb + flux_n;
  while (flux_lamb != end) {
    *flux_lamb *= 1 + red;
    *flux_val /= 1 + red;
    ++flux_lamb;
    ++flux_val;
  }
}

/*
  Limit the size of the data in memory
*/
void free_reduce_memory(std::vector<double>& flux_lamb,
                        std::vector<double>& flux_val, double red,
                        const vector<flt>& allFlt) {
  // Only in the case z>0 and lamb_flux is defined
  if (!((red >= 1.e-20) && (flux_lamb.size() > 0))) return;

  std::vector<bool> flags(flux_lamb.size(), false);
  // Keep the two extreme for interpolation
  flags.front() = true;
  flags.back() = true;

  for (size_t k = 1; k < flux_lamb.size() - 1; ++k) {
    for (const auto& flt : allFlt) {
      // Set the flag if the current SED point is within the filter support,
      // Keep the value just before the filter
      if ((flux_lamb[k] <= flt.lmin()) && (flux_lamb[k + 1] >= flt.lmin())) {
        flags[k] = true;
        break;
      }
      // Keep the values inside the filter
      if ((flux_lamb[k] >= flt.lmin()) && (flux_lamb[k] <= flt.lmax())) {
        flags[k] = true;
        break;
      }
      // Keep the value just after the filter
      if ((flux_lamb[k - 1] <= flt.lmax()) && (flux_lamb[k] >= flt.lmax())) {
        flags[k] = true;
        break;
      }
    }
  }

  // Loop over the SED and push in reducedSED only the part below the filter
  // curves
  size_t skipped = 0;
  for (size_t k = 0; k < flux_lamb.size(); ++k) {
    if (flags[k]) {
      flux_lamb[k - skipped] = flux_lamb[k];
      flux_val[k - skipped] = flux_val[k];
    } else {
      skipped++;
    }
  }
  flux_lamb.resize(flux_lamb.size() - skipped);
  flux_lamb.shrink_to_fit();
  flux_val.resize(flux_val.size() - skipped);
  flux_val.shrink_to_fit();
}

class SoALinearCursor {
  const std::vector<double>& lambs;
  const std::vector<double>& vals;
  size_t idx = 0;

 public:
  explicit SoALinearCursor(const std::vector<double>& lambs,
                           const std::vector<double>& vals)
      : lambs(lambs), vals(vals) {}

  /// xi must lie in [c.front().lamb, c.back().lamb] and be >= the previous xi
  double operator()(double xi) {
    if (xi == lambs.front()) return vals.front();
    if (xi == lambs.back()) return vals.back();
    // first node with lamb >= xi (identical to std::lower_bound from idx)
    while (lambs[idx] < xi) ++idx;
    const double x0 = lambs[idx - 1], x1 = lambs[idx];
    const double y0 = vals[idx - 1], y1 = vals[idx];
    const double t = (xi - x0) / (x1 - x0);
    return y0 + t * (y1 - y0);
  }
};

class LinearCursor {
  const oneElVector& c;
  size_t idx = 0;

 public:
  explicit LinearCursor(const oneElVector& curve) : c(curve) {}

  /// xi must lie in [c.front().lamb, c.back().lamb] and be >= the previous xi
  double operator()(double xi) {
    if (xi == c.front().lamb) return c.front().val;
    if (xi == c.back().lamb) return c.back().val;
    // first node with lamb >= xi (identical to std::lower_bound from idx)
    while (c[idx].lamb < xi) ++idx;
    const double x0 = c[idx - 1].lamb, x1 = c[idx].lamb;
    const double y0 = c[idx - 1].val, y1 = c[idx].val;
    const double t = (xi - x0) / (x1 - x0);
    return y0 + t * (y1 - y0);
  }
};

array<double, 6> free_integrateSED(const std::vector<double>& flux_lamb,
                                   const std::vector<double>& flux_val,
                                   const flt& filter) {
  // don't integrate if:
  // - the lowest lambda of the SED above the minimum lambda of the filter
  // - the highest lambda of the SED below the maximum lambda of the filter
  if (flux_lamb.front() > filter.lmin() || flux_lamb.back() < filter.lmax()) {
    return array<double, 6>{INVALID_VAL, INVALID_VAL, INVALID_VAL,
                            INVALID_VAL, INVALID_VAL, INVALID_VAL};
  }

  // Single pass over the sorted union of the SED and filter wavelengths,
  // restricted to their intersection [lo, hi] and without duplicates. SED and
  // filter are interpolated on the fly at each grid point, and the trapezoid
  // contribution of each interval is accumulated: no intermediate vector is
  // allocated. Both inputs are required to be sorted in increasing lambda.
  const oneElVector& trans = filter.lamb_trans;
  const double lo = std::max(flux_lamb.front(), trans.front().lamb);
  const double hi = std::min(flux_lamb.back(), trans.back().lamb);

  SoALinearCursor sed_at(flux_lamb, flux_val);
  LinearCursor trans_at(trans);
  size_t i = 0, j = 0;
  const size_t ni = flux_lamb.size(), nj = trans.size();

  double r0 = 0, r1 = 0, r2 = 0, r3 = 0, r4 = 0, r5 = 0;
  bool have_prev = false;
  double xp = 0, tp = 0, fp = 0;  // previous grid point and its values
  while (i < ni || j < nj) {
    // next smallest wavelength of the merged lists
    double x;
    if (j == nj || (i < ni && flux_lamb[i] <= trans[j].lamb))
      x = flux_lamb[i++];
    else
      x = trans[j++].lamb;
    if (x < lo) continue;
    if (x > hi) break;
    if (have_prev && x == xp) continue;  // same wavelength in both lists

    const double tx = trans_at(x), fx = sed_at(x);
    if (have_prev) {
      // lambda mean
      double lmean = (xp + x) / 2;
      // trans mean
      double tmean = (tp + tx) / 2;
      // flux mean
      double fmean = (fp + fx) / 2;
      // delta lambda
      double dlbd = (x - xp);
      double tmp = tmean * dlbd;
      // integral T dlambda
      r0 += tmp;
      // integral (T*lambda) dlambda
      r2 += tmp * lmean;
      // integral (F*T) dlambda
      r3 += tmp * fmean;
      // integral (F*T*lambda) dlambda
      r4 += tmp * fmean * lmean;
      // integral (T/lambda^2) dlambda
      r5 += tmp / pow(lmean, 2);
    }
    xp = x;
    tp = tx;
    fp = fx;
    have_prev = true;
  }
  // integral (T*c/lambda**2) dlambda
  r1 = r5 * c;

  return array<double, 6>{r0, r1, r2, r3, r4, r5};
}

void free_compute_magnitudes(const std::vector<double>& flux_lamb,
                             const std::vector<double>& flux_val,
                             double distMod,
                             const std::vector<flt>& filters,
                             std::vector<double>& integrated_fluxes,
                             std::vector<double>& mag) {
  integrated_fluxes.reserve(filters.size());
  for (const auto& filter : filters) {
    // Derive the AB magnitudes in each filter
    auto intFlux = free_integrateSED(flux_lamb, flux_val, filter);
    integrated_fluxes.push_back(intFlux[3]);
    double val;
    if (intFlux[3] != INVALID_VAL) {
      if (intFlux[3] > 0.0) {
        val = -2.5 * LOG10D(intFlux[3] / intFlux[1] * filter.fcorr) - 48.6 +
              distMod;
      } else
        val = HIGH_MAG;
    } else
      val = INVALID_MAG;
    // mag stored into the vector of SED
    mag.push_back(val);
  }
}
}  // namespace
