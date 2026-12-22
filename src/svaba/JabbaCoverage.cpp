#include "JabbaCoverage.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <sstream>

#include "SeqLib/RefGenome.h"
#include "SvabaLogger.h"
#include "SvabaUtils.h"
#include "gzstream.h"
#include <zlib.h>
#include <cstring>

namespace {

const double kNA = std::numeric_limits<double>::quiet_NaN();

// fewest fragments (any MAPQ) in a bin for its mappability to be estimated
const uint32_t kMinForMap = 10;

// MAPQ-pass share at or above which a bin counts as fully mappable
const double kMapFull = 0.95;

// R's default (type 7) quantile of an already sorted vector
double quantileSorted(const std::vector<double>& v, double p) {
  if (v.empty())
    return kNA;
  const double h = (v.size() - 1) * p;
  const size_t lo = static_cast<size_t>(std::floor(h));
  const size_t hi = std::min(v.size() - 1, lo + 1);
  return v[lo] + (h - lo) * (v[hi] - v[lo]);
}

// Local quadratic regression with tricube weights over the nearest
// span * n points (what R's loess(y ~ x, span) fits), evaluated on an even grid
// across the range of x and read back by linear interpolation. Unlike
// fragCounter's plain loess, the fit is then re-weighted by residual
// (Cleveland's bisquare robustness iterations, R's family = "symmetric"), so
// bins whose depth is off for copy-number reasons do not bend the bias curve.
class LoessCurve {
 public:

  // (x, y) pairs; sorted here
  bool fit(std::vector<std::pair<double, double>>& pts, double span, int ngrid = 256) {
    ok_ = false;
    const size_t n = pts.size();
    if (n < 20)
      return false;
    std::sort(pts.begin(), pts.end());
    lo_ = pts.front().first;
    hi_ = pts.back().first;
    if (!(hi_ > lo_))
      return false;
    const size_t q = std::min(n, std::max<size_t>(3, static_cast<size_t>(std::floor(span * n + 1e-5))));
    std::vector<double> rw(n, 1.0); // robustness weights
    const int kRobustIter = 3;
    for (int it = 0; ; ++it) {
      fitOnce(pts, rw, q, ngrid);
      ok_ = true;
      if (it == kRobustIter)
	break;
      std::vector<double> res(n), absres(n);
      for (size_t i = 0; i < n; ++i) {
	const double p = predict(pts[i].first);
	res[i] = std::isfinite(p) ? pts[i].second - p : 0.0;
	absres[i] = std::fabs(res[i]);
      }
      std::nth_element(absres.begin(), absres.begin() + n / 2, absres.end());
      const double s6 = 6.0 * absres[n / 2];
      if (!(s6 > 0))
	break;
      for (size_t i = 0; i < n; ++i) {
	const double r = std::fabs(res[i]) / s6;
	const double a = 1.0 - r * r;
	rw[i] = r < 1.0 ? a * a : 0.0;
      }
    }
    return true;
  }

  // NA outside the fitted range, as R's predict.loess gives
  double predict(double x) const {
    if (!ok_ || !(x >= lo_) || !(x <= hi_))
      return kNA;
    const double f = (x - lo_) / (hi_ - lo_) * (grid_.size() - 1);
    const size_t i = std::min(grid_.size() - 2, static_cast<size_t>(std::floor(f)));
    // a grid point can be NA when every point near it was down-weighted to 0
    if (!std::isfinite(grid_[i]) || !std::isfinite(grid_[i + 1]))
      return kNA;
    return grid_[i] + (f - i) * (grid_[i + 1] - grid_[i]);
  }

 private:

  void fitOnce(const std::vector<std::pair<double, double>>& pts,
	       const std::vector<double>& rw, size_t q, int ngrid) {
    const size_t n = pts.size();
    grid_.assign(ngrid, kNA);
    size_t left = 0; // window is pts[left, left + q)
    for (int g = 0; g < ngrid; ++g) {
      const double x0 = lo_ + (hi_ - lo_) * g / (ngrid - 1);
      // slide the q-point window right while that brings the far end closer
      while (left + q < n &&
	     pts[left + q].first - x0 < x0 - pts[left].first)
	++left;
      // bandwidth: a little past the q-th nearest point, so that points
      // sitting exactly at that distance still carry weight
      const double hq = std::max(x0 - pts[left].first, pts[left + q - 1].first - x0);
      const double h = 1.05 * hq;
      // The q-point window cuts arbitrarily through a run of tied x values
      // (and ties are sorted by y, so the cut would be a biased sample of
      // them). Take every point within the q-th nearest distance instead.
      const auto xless = [](const std::pair<double, double>& a, double v) { return a.first < v; };
      const auto xgreater = [](double v, const std::pair<double, double>& a) { return v < a.first; };
      const size_t wlo = std::lower_bound(pts.begin(), pts.end(), x0 - hq, xless) - pts.begin();
      const size_t whi = std::upper_bound(pts.begin(), pts.end(), x0 + hq, xgreater) - pts.begin();
      // weighted least squares on (1, u, u^2), u = (x - x0) / h in [-1, 1];
      // the fitted value at x0 is the intercept
      double s0 = 0, s1 = 0, s2 = 0, s3 = 0, s4 = 0, t0 = 0, t1 = 0, t2 = 0;
      for (size_t i = wlo; i < whi; ++i) {
	double u = 0, w = 1.0;
	if (h > 0) {
	  u = (pts[i].first - x0) / h;
	  const double au = std::fabs(u);
	  if (au >= 1.0)
	    continue;
	  const double a = 1.0 - au * au * au;
	  w = a * a * a;
	}
	w *= rw[i];
	if (w <= 0)
	  continue;
	const double u2 = u * u;
	s0 += w; s1 += w * u; s2 += w * u2; s3 += w * u2 * u; s4 += w * u2 * u2;
	t0 += w * pts[i].second; t1 += w * u * pts[i].second; t2 += w * u2 * pts[i].second;
      }
      if (s0 <= 0)
	continue;
      // Cramer's rule for the intercept of
      //   [s0 s1 s2][a]   [t0]
      //   [s1 s2 s3][b] = [t1]
      //   [s2 s3 s4][c]   [t2]
      // With u scaled, every moment is at most s0, so the determinants can be
      // judged against powers of s0. When the x values in the window are too
      // bunched for a quadratic (e.g. most bins sharing one covariate value),
      // fall back to a local line, then to the weighted mean.
      const double det3 = s0 * (s2 * s4 - s3 * s3) - s1 * (s1 * s4 - s3 * s2) +
	s2 * (s1 * s3 - s2 * s2);
      const double det2 = s0 * s2 - s1 * s1;
      if (det3 > 1e-6 * s0 * s0 * s0) {
	const double deta = t0 * (s2 * s4 - s3 * s3) - s1 * (t1 * s4 - s3 * t2) +
	  s2 * (t1 * s3 - s2 * t2);
	grid_[g] = deta / det3;
      } else if (det2 > 1e-6 * s0 * s0) {
	grid_[g] = (t0 * s2 - s1 * t1) / det2;
      } else {
	grid_[g] = t0 / s0;
      }
    }
    // a grid point with no usable neighbours takes the value of the line
    // between the nearest fitted grid points either side (or the nearest one)
    int prev = -1;
    for (int g = 0; g < ngrid; ++g) {
      if (!std::isfinite(grid_[g]))
	continue;
      for (int k = prev + 1; k < g; ++k)
	grid_[k] = prev < 0 ? grid_[g]
	  : grid_[prev] + (grid_[g] - grid_[prev]) * (k - prev) / (g - prev);
      prev = g;
    }
    for (int k = prev + 1; k < ngrid && prev >= 0; ++k)
      grid_[k] = grid_[prev];
  }

  bool ok_ = false;
  double lo_ = 0, hi_ = 0;
  std::vector<double> grid_;
};

// fragCounter's bias correction (multicoco, mono scale): for each covariate in
// turn, fit loess(reads ~ covariate, span 0.3) on up to 50,000 well-behaved
// bins and divide every bin by its fitted value. `block` gives each bin a
// coarse neighbourhood id; the fit is made on reads divided by the
// neighbourhood median so that copy-number changes do not masquerade as bias
// (fragCounter does this with a DNAcopy presegmentation).
void correctBias(std::vector<double>& reads,
		 const std::vector<const std::vector<double>*>& covariates,
		 const std::vector<uint32_t>& block, uint32_t nblock,
		 std::vector<std::string>& notes) {

  const size_t n = reads.size();
  const size_t kSample = 50000;
  const double kDoutlier = 0.001, kRoutlier = 0.01;

  // valid: every covariate known
  std::vector<char> ideal(n, 1);
  for (const auto* cv : covariates)
    for (size_t i = 0; i < n; ++i)
      if (!std::isfinite((*cv)[i]))
	ideal[i] = 0;
  for (size_t i = 0; i < n; ++i)
    if (!std::isfinite(reads[i]))
      ideal[i] = 0;

  // bins with no reads are not used for the fit
  {
    size_t npos = 0;
    for (size_t i = 0; i < n; ++i) {
      if (ideal[i] && !(reads[i] > 0))
	ideal[i] = 0;
      npos += ideal[i];
    }
    if (npos < 100) {
      notes.push_back("too few bins with coverage; left uncorrected");
      return;
    }
  }
  // covariate domains
  for (const auto* cv : covariates) {
    std::vector<double> v;
    for (size_t i = 0; i < n; ++i)
      if (std::isfinite((*cv)[i]))
	v.push_back((*cv)[i]);
    std::sort(v.begin(), v.end());
    const double dlo = quantileSorted(v, kDoutlier), dhi = quantileSorted(v, 1 - kDoutlier);
    for (size_t i = 0; i < n; ++i)
      if (ideal[i] && ((*cv)[i] < dlo || (*cv)[i] > dhi))
	ideal[i] = 0;
  }

  size_t nideal = 0;
  for (size_t i = 0; i < n; ++i)
    nideal += ideal[i];
  if (nideal <= 10) {
    notes.push_back("too few bins for the loess fit; left uncorrected");
    return;
  }
  // an even, deterministic subsample of the ideal bins
  const size_t stride = std::max<size_t>(1, nideal / kSample);

  for (size_t f = 0; f < covariates.size(); ++f) {
    const std::vector<double>& cv = *covariates[f];

    // The curve is fit to reads / (median reads of the 5 Mb neighbourhood), so
    // that copy number drops out. That median carries the bias of its own
    // neighbourhood (GC content varies at the megabase scale), which flattens
    // the fitted curve: one pass under-corrects, badly so for a library with
    // strong GC bias. So iterate: take the medians from the reads as corrected
    // by the previous round's curve, refit, and stop when the corrected values
    // settle.
    std::vector<double> est(reads); // reads with this covariate's bias removed
    bool have = false;
    const int kRounds = 10;
    double xref = kNA; // covariate value at which the curve is scaled to 1
    std::vector<double> probe, last; // the curve at fixed covariate values, round to round
    for (int round = 0; round < kRounds; ++round) {

      // Outlying bins (deletions, amplifications, artifacts) are left out by
      // their corrected depth, not their raw depth: in a library with strong
      // bias the lowest raw counts are simply the bins at one end of the
      // covariate, and trimming them would bend the curve there. Round 0 has
      // no corrected depth yet and trims nothing; the fit itself is robust.
      double rlo = -std::numeric_limits<double>::infinity();
      double rhi = std::numeric_limits<double>::infinity();
      if (round > 0) {
	std::vector<double> v;
	for (size_t i = 0; i < n; ++i)
	  if (ideal[i] && std::isfinite(est[i]))
	    v.push_back(est[i]);
	std::sort(v.begin(), v.end());
	if (v.size() >= 100) {
	  rlo = quantileSorted(v, kRoutlier);
	  rhi = quantileSorted(v, 1 - kRoutlier);
	}
      }
      auto use = [&](size_t i) {
	return ideal[i] && std::isfinite(est[i]) && est[i] > rlo && est[i] <= rhi;
      };

      std::vector<std::vector<double>> per(nblock);
      for (size_t i = 0; i < n; ++i)
	if (use(i))
	  per[block[i]].push_back(est[i]);
      std::vector<double> med(nblock, kNA);
      for (uint32_t b = 0; b < nblock; ++b) {
	if (per[b].size() < 50)
	  continue;
	std::sort(per[b].begin(), per[b].end());
	med[b] = quantileSorted(per[b], 0.5);
      }

      std::vector<std::pair<double, double>> pts;
      size_t seen = 0;
      for (size_t i = 0; i < n; ++i) {
	if (!use(i))
	  continue;
	if (seen++ % stride != 0)
	  continue;
	const double m = med[block[i]];
	if (!(m > 0))
	  continue;
	pts.emplace_back(cv[i], reads[i] / m);
      }

      LoessCurve curve;
      if (!curve.fit(pts, 0.3))
	break;
      have = true;
      if (!std::isfinite(xref)) { // pts is sorted by the fit
	xref = pts[pts.size() / 2].first;
	for (int q = 1; q < 20; ++q)
	  probe.push_back(pts[pts.size() * q / 20].first);
      }
      const double scale = curve.predict(xref);
      if (!(scale > 0))
	break;

      // settled when the curve moves under 1% anywhere between the 5th and
      // 95th percentile of the covariate
      double maxchg = std::numeric_limits<double>::infinity();
      std::vector<double> now;
      for (double x : probe)
	now.push_back(curve.predict(x) / scale);
      if (!last.empty()) {
	maxchg = 0;
	for (size_t k = 0; k < now.size(); ++k)
	  if (std::isfinite(now[k]) && std::isfinite(last[k]) && last[k] > 0)
	    maxchg = std::max(maxchg, std::fabs(now[k] / last[k] - 1));
      }
      last.swap(now);
      for (size_t i = 0; i < n; ++i) {
	if (!std::isfinite(reads[i]))
	  continue;
	const double p = curve.predict(cv[i]) / scale;
	const double e = (std::isfinite(p) && p > 0) ? reads[i] / p : kNA;
	est[i] = e;
      }
      if (maxchg < 0.01)
	break;
    }
    if (!have) {
      notes.push_back("loess fit " + std::to_string(f + 1) + " failed; skipped");
      continue;
    }
    reads.swap(est);
  }
}

// scale so the finite values average 1
void meanNormalize(std::vector<double>& v) {
  double s = 0;
  size_t n = 0;
  for (double x : v)
    if (std::isfinite(x)) { s += x; ++n; }
  if (n == 0 || s <= 0)
    return;
  const double m = s / n;
  for (double& x : v)
    x /= m;
}

void put(std::ostream& o, double x) {
  if (std::isfinite(x))
    o << x;
  else
    o << "NA";
}

// one output row: a bin (1-based start, inclusive end)
struct CovRow {
  std::string chr;
  int64_t start = 0, end = 0;
};

// tumor / normal ratio (corrected tumor depth without a normal), mean 1
std::vector<double> covRatio(const std::vector<double>& tcor,
			     const std::vector<double>& ncor, bool have_normal) {
  std::vector<double> ratio(tcor.size(), kNA);
  for (size_t i = 0; i < tcor.size(); ++i) {
    if (!have_normal)
      ratio[i] = tcor[i];
    else if (std::isfinite(tcor[i]) && std::isfinite(ncor[i]) && ncor[i] > 0)
      ratio[i] = tcor[i] / ncor[i];
  }
  if (have_normal)
    meanNormalize(ratio);
  return ratio;
}

// write one coverage file; returns the number of bins with a ratio
size_t writeCovFile(const std::string& file, const std::vector<CovRow>& rows,
		    const std::vector<double>& gc, const std::vector<double>& map,
		    bool any_map,
		    const std::vector<double>& treads, const std::vector<double>& tcor,
		    const std::vector<double>& nreads, const std::vector<double>& ncor,
		    bool have_normal, const std::vector<double>& ratio) {
  ogzstream os;
  svabaUtils::fopen(file, os);
  os << "seqnames\tstart\tend\tgc";
  if (any_map)
    os << "\tmap";
  os << "\ttumor.reads\ttumor.corrected";
  if (have_normal)
    os << "\tnormal.reads\tnormal.corrected";
  os << "\tratio\n";
  size_t nfinite = 0;
  for (size_t i = 0; i < rows.size(); ++i) {
    os << rows[i].chr << '\t' << rows[i].start << '\t' << rows[i].end << '\t';
    put(os, gc[i]);
    if (any_map) { os << '\t'; put(os, map[i]); }
    os << '\t'; put(os, treads[i]);
    os << '\t'; put(os, tcor[i]);
    if (have_normal) {
      os << '\t'; put(os, nreads[i]);
      os << '\t'; put(os, ncor[i]);
    }
    os << '\t'; put(os, ratio[i]);
    os << '\n';
    nfinite += std::isfinite(ratio[i]);
  }
  os.close();
  return nfinite;
}

} // namespace

JabbaCoverage::JabbaCoverage(const SeqLib::BamHeader& header, int window,
			     int minmapq, bool paired,
			     const std::vector<std::string>& prefixes)
  : window_(window), minmapq_(minmapq), paired_(paired) {

  std::vector<std::string> pf(prefixes);
  std::sort(pf.begin(), pf.end());
  bool any_tumor = false;
  for (const auto& p : pf)
    any_tumor = any_tumor || p.empty() || p[0] != 'n';
  for (const auto& p : pf) {
    if (any_tumor && !p.empty() && p[0] == 'n') {
      have_normal_ = true;
    } else {
      slot_[p] = static_cast<int>(tumors_.size());
      tumors_.push_back(p);
    }
  }
  if (have_normal_)
    for (const auto& p : pf)
      if (!slot_.count(p))
	slot_[p] = static_cast<int>(tumors_.size());
  counts_.resize(tumors_.size() + (have_normal_ ? 1 : 0));

  const int nseq = header.NumSequences();
  chrname_.reserve(nseq);
  for (int i = 0; i < nseq; ++i) {
    chrname_.push_back(header.IDtoName(i));
    chrlen_.push_back(header.GetSequenceLength(i));
    offset_.push_back(total_bins_);
    nbins_.push_back((static_cast<int64_t>(chrlen_.back()) + window_ - 1) / window_);
    total_bins_ += nbins_.back();
  }
  for (auto& c : counts_) {
    c.reset(new std::atomic<uint32_t>[total_bins_]);
    for (size_t i = 0; i < total_bins_; ++i)
      c[i].store(0, std::memory_order_relaxed);
  }
  anymapq_.reset(new std::atomic<uint32_t>[total_bins_]);
  for (size_t i = 0; i < total_bins_; ++i)
    anymapq_[i].store(0, std::memory_order_relaxed);
  covered_bp_.assign(total_bins_, 0);
}

void JabbaCoverage::setRegions(const SeqLib::GRC& regions) {

  struct R { int32_t chr, p1, p2; };
  std::vector<R> rs;
  rs.reserve(regions.size());
  for (const auto& g : regions)
    if (g.chr >= 0 && g.chr < static_cast<int32_t>(nbins_.size()))
      rs.push_back({g.chr, g.pos1, g.pos2});
  std::sort(rs.begin(), rs.end(), [](const R& a, const R& b) {
    return a.chr != b.chr ? a.chr < b.chr : (a.p1 != b.p1 ? a.p1 < b.p1 : a.p2 < b.p2);
  });

  cores_.clear();
  std::fill(covered_bp_.begin(), covered_bp_.end(), 0);

  for (size_t i = 0; i < rs.size(); ++i) {
    // a chunk owns the read starts from its own start up to the start of the
    // next chunk when the two overlap or abut (the usual case: chunks are
    // padded windows), else up to its own end
    Core c;
    c.start = std::max(0, rs[i].p1);
    c.end   = std::min(chrlen_[rs[i].chr], rs[i].p2);
    if (i + 1 < rs.size() && rs[i + 1].chr == rs[i].chr && rs[i + 1].p1 <= c.end)
      c.end = std::max(c.start, rs[i + 1].p1);
    // never start inside what the previous chunk already owns
    if (i > 0 && rs[i - 1].chr == rs[i].chr) {
      auto it = cores_.find(key(rs[i - 1].chr, rs[i - 1].p1));
      if (it != cores_.end() && it->second.end > c.start)
	c.start = std::min(c.end, it->second.end);
    }
    cores_[key(rs[i].chr, rs[i].p1)] = c;

    for (int64_t p = c.start; p < c.end; ) {
      const int64_t bin  = p / window_;
      const int64_t stop = std::min<int64_t>(c.end, (bin + 1) * window_);
      covered_bp_[offset_[rs[i].chr] + bin] += static_cast<uint32_t>(stop - p);
      p = stop;
    }
  }
}

bool JabbaCoverage::loadMapTrack(const std::string& file, SvabaLogger& logger) {

  gzFile fp = gzopen(file.c_str(), "rb");
  if (!fp) {
    logger.log(true, true, "--jabba-map: could not open ", file);
    return false;
  }
  std::unordered_map<std::string, int32_t> id;
  for (size_t i = 0; i < chrname_.size(); ++i)
    id[chrname_[i]] = static_cast<int32_t>(i);

  track_sum_.assign(total_bins_, 0.0f);
  track_bp_.assign(total_bins_, 0);

  size_t nline = 0, nused = 0, nskip_chr = 0, nbad = 0;
  std::string last_name;
  int32_t last_id = -1;
  char buf[4096];
  while (gzgets(fp, buf, sizeof(buf))) {
    ++nline;
    if (buf[0] == '#' || buf[0] == '\n' || !std::strncmp(buf, "track", 5) ||
	!std::strncmp(buf, "browser", 7))
      continue;
    char* save = nullptr;
    const char* f0 = strtok_r(buf, "\t \n\r", &save);
    const char* f1 = strtok_r(nullptr, "\t \n\r", &save);
    const char* f2 = strtok_r(nullptr, "\t \n\r", &save);
    const char* f3 = strtok_r(nullptr, "\t \n\r", &save);
    if (!f0 || !f1 || !f2 || !f3) { ++nbad; continue; }
    char* e1 = nullptr; char* e2 = nullptr; char* e3 = nullptr;
    const long long s = std::strtoll(f1, &e1, 10);
    const long long e = std::strtoll(f2, &e2, 10);
    const double score = std::strtod(f3, &e3);
    if (*e1 || *e2 || e3 == f3 || e <= s || s < 0 || !std::isfinite(score)) {
      ++nbad; // also skips a column-header line
      continue;
    }
    if (last_id < 0 || last_name != f0) {
      last_name = f0;
      auto it = id.find(last_name);
      if (it == id.end()) // try the other "chr" convention
	it = id.find(last_name.compare(0, 3, "chr") == 0 ? last_name.substr(3)
		     : "chr" + last_name);
      last_id = it == id.end() ? -2 : it->second;
    }
    if (last_id < 0) { ++nskip_chr; continue; }
    const int64_t end = std::min<long long>(e, chrlen_[last_id]);
    for (int64_t p = s; p < end; ) {
      const int64_t bin  = p / window_;
      const int64_t stop = std::min<int64_t>(end, (bin + 1) * window_);
      const size_t i = offset_[last_id] + bin;
      track_sum_[i] += static_cast<float>(score * (stop - p));
      track_bp_[i]  += static_cast<uint32_t>(stop - p);
      p = stop;
    }
    ++nused;
  }
  gzclose(fp);

  if (nused == 0) {
    logger.log(true, true, "--jabba-map: no usable intervals in ", file,
	       " (need chrom, start, end, score; contig names as in the BAM)");
    track_sum_.clear();
    track_bp_.clear();
    return false;
  }
  has_track_ = true;
  logger.log(true, true, "--jabba-map: read ", SeqLib::AddCommas(nused),
	     " mappability intervals from ", file,
	     nskip_chr ? " (" + SeqLib::AddCommas(nskip_chr) + " on contigs not in the BAM)" : std::string(),
	     nbad ? " (" + SeqLib::AddCommas(nbad) + " unparseable lines skipped)" : std::string());
  return true;
}

bool JabbaCoverage::core(const SeqLib::GenomicRegion& region, Core& c) const {
  auto it = cores_.find(key(region.chr, region.pos1));
  if (it == cores_.end())
    return false;
  c = it->second;
  return true;
}

bool JabbaCoverage::write(const std::string& id, const std::string& ref_fasta,
			  SvabaLogger& logger) const {

  const bool have_normal = have_normal_;
  const size_t nt = tumors_.size();

  SeqLib::RefGenome ref;
  if (!ref.LoadIndex(ref_fasta)) {
    logger.log(true, true, "--jabba: could not open reference ", ref_fasta,
	       "; coverage not written");
    return false;
  }

  // bins that go in the file: every bin of a contig the run touched. A bin is
  // complete when all of it lies inside chunk cores; the bins just right of an
  // incomplete one are also dropped, because the reads that would be counted
  // there start in the part that was not read.
  const int pad = std::max(1, (500 + window_ - 1) / window_);

  std::vector<CovRow> rows;
  std::vector<double> gc, map, nreads;
  std::vector<std::vector<double>> treads(nt);
  std::vector<uint32_t> block;
  std::vector<char> complete;
  uint32_t nblock = 0;
  const int64_t bins_per_block = std::max<int64_t>(1, 5000000 / window_);
  bool any_map = false;

  for (size_t chr = 0; chr < nbins_.size(); ++chr) {
    bool touched = false;
    for (int64_t b = 0; b < nbins_[chr] && !touched; ++b)
      touched = covered_bp_[offset_[chr] + b] > 0;
    if (!touched)
      continue;

    std::string seq;
    try {
      seq = ref.QueryRegion(chrname_[chr], 0, chrlen_[chr] - 1);
    } catch (...) {
      seq.clear();
    }

    int since_incomplete = 0; // bins since the last incomplete one
    for (int64_t b = 0; b < nbins_[chr]; ++b) {
      const size_t i = offset_[chr] + b;
      const int64_t s = b * window_;
      const int64_t e = std::min<int64_t>(chrlen_[chr], s + window_);
      const bool full = covered_bp_[i] >= static_cast<uint32_t>(e - s);
      since_incomplete = full ? since_incomplete + 1 : 0;
      const bool ok = full && (since_incomplete > pad || b < since_incomplete);

      // GC fraction of the called (non-N) bases; NA when over half is N
      double g = kNA;
      if (static_cast<int64_t>(seq.size()) >= e) {
	int ngc = 0, nacgt = 0;
	for (int64_t p = s; p < e; ++p) {
	  switch (seq[p]) {
	  case 'G': case 'C': case 'g': case 'c': ++ngc; ++nacgt; break;
	  case 'A': case 'T': case 'a': case 't': ++nacgt; break;
	  default: break;
	  }
	}
	if (2 * nacgt >= (e - s) && nacgt > 0)
	  g = static_cast<double>(ngc) / nacgt;
      }

      const uint32_t mn = anymapq_[i].load(std::memory_order_relaxed);
      double m = kNA;
      if (has_track_) {
	// external track: mean score over the bin, when it covers at least half
	if (2 * static_cast<int64_t>(track_bp_[i]) >= (e - s)) {
	  m = track_sum_[i] / track_bp_[i];
	  any_map = true;
	}
      } else if (ok && mn >= kMinForMap) {
	uint64_t pass = 0; // all BAMs pooled
	for (const auto& cnt : counts_)
	  pass += cnt[i].load(std::memory_order_relaxed);
	m = static_cast<double>(pass) / mn;
	// Treat nearly-all-unique bins as fully mappable. Without this the
	// covariate tracks depth: a deep (amplified) bin always has a few
	// low-MAPQ fragments and reads 0.99x, a shallow one reads exactly 1,
	// and the fit would mistake copy number for a mappability effect.
	if (m >= kMapFull)
	  m = 1.0;
	any_map = true;
      }

      rows.push_back({chrname_[chr], s + 1, e});
      gc.push_back(g);
      map.push_back(m);
      complete.push_back(ok);
      for (size_t t = 0; t < nt; ++t)
	treads[t].push_back(ok ? counts_[t][i].load(std::memory_order_relaxed) : kNA);
      if (have_normal)
	nreads.push_back(ok ? counts_[nt][i].load(std::memory_order_relaxed) : kNA);
      block.push_back(nblock + static_cast<uint32_t>(b / bins_per_block));
    }
    nblock += static_cast<uint32_t>((nbins_[chr] + bins_per_block - 1) / bins_per_block);
  }

  if (rows.empty()) {
    logger.log(true, true, "--jabba: no bins were covered; coverage not written");
    return false;
  }

  std::vector<const std::vector<double>*> covs{&gc};
  if (any_map)
    covs.push_back(&map);

  // the normal is corrected once and shared by every tumor's file
  std::vector<double> ncor = nreads;
  if (have_normal) {
    std::vector<std::string> notes;
    correctBias(ncor, covs, block, nblock, notes);
    meanNormalize(ncor);
    for (const auto& s : notes)
      logger.log(true, true, "--jabba: normal: ", s);
  }

  for (size_t t = 0; t < nt; ++t) {

    const std::string file = nt == 1 ? id + ".jabba.cov.txt.gz"
      : id + "." + tumors_[t] + ".jabba.cov.txt.gz";

    std::vector<std::string> notes;
    std::vector<double> tcor = treads[t];
    correctBias(tcor, covs, block, nblock, notes);
    meanNormalize(tcor);
    for (const auto& s : notes)
      logger.log(true, true, "--jabba: ", tumors_[t], ": ", s);

    const std::vector<double> ratio = covRatio(tcor, ncor, have_normal);
    const size_t nfinite = writeCovFile(file, rows, gc, map, any_map, treads[t], tcor,
					nreads, ncor, have_normal, ratio);

    logger.log(true, true, "--jabba: wrote ", SeqLib::AddCommas(rows.size()), " ",
	       window_, " bp bins (", SeqLib::AddCommas(nfinite),
	       " with a coverage value) for ", tumors_[t], " to ", file);
  }
  return true;
}

// `svaba jabba-cov`: redo the bias correction of an existing --jabba coverage
// file from the raw counts, GC and mappability it already holds.
void runJabbaCov(int argc, char** argv) {

  std::string in, out;
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    if ((a == "-i" || a == "--input") && i + 1 < argc) in = argv[++i];
    else if ((a == "-o" || a == "--output") && i + 1 < argc) out = argv[++i];
    else { in.clear(); break; }
  }
  if (in.empty() || out.empty() || in == out) {
    std::cerr <<
      "\nUsage: svaba jabba-cov -i IN.jabba.cov.txt.gz -o OUT.jabba.cov.txt.gz\n\n"
      "  Redo the GC / mappability correction of a coverage file written by\n"
      "  `svaba run --jabba`, from the raw counts, GC and mappability columns it\n"
      "  already holds. No BAM or reference is read. Use it to bring a file from\n"
      "  an older svaba up to the current correction without rerunning svaba.\n"
      "  The corrected and ratio columns are replaced; all else is kept.\n\n";
    exit(in.empty() && out.empty() ? EXIT_SUCCESS : EXIT_FAILURE);
  }

  gzFile fp = gzopen(in.c_str(), "rb");
  if (!fp) {
    std::cerr << "svaba jabba-cov: could not open " << in << std::endl;
    exit(EXIT_FAILURE);
  }
  auto split = [](char* line) {
    std::vector<char*> f;
    char* save = nullptr;
    for (char* t = strtok_r(line, "\t\n\r", &save); t; t = strtok_r(nullptr, "\t\n\r", &save))
      f.push_back(t);
    return f;
  };
  auto num = [](const char* t) {
    char* e = nullptr;
    const double v = std::strtod(t, &e);
    return (e == t || *e) ? kNA : v;   // "NA" and the like
  };

  char buf[8192];
  int cgc = -1, cmap = -1, ctr = -1, cnr = -1;
  size_t ncol = 0;
  if (gzgets(fp, buf, sizeof(buf))) {
    const std::vector<char*> h = split(buf);
    ncol = h.size();
    for (size_t i = 0; i < h.size(); ++i) {
      const std::string c = h[i];
      if (c == "gc") cgc = i;
      else if (c == "map") cmap = i;
      else if (c == "tumor.reads") ctr = i;
      else if (c == "normal.reads") cnr = i;
    }
  }
  if (cgc < 0 || ctr < 0) {
    std::cerr << "svaba jabba-cov: " << in << " is not a --jabba coverage file "
	      << "(no gc / tumor.reads columns)" << std::endl;
    exit(EXIT_FAILURE);
  }
  const bool have_normal = cnr >= 0, any_map = cmap >= 0;

  std::vector<CovRow> rows;
  std::vector<double> gc, map, treads, nreads;
  std::vector<uint32_t> block;
  uint32_t nblock = 0;
  std::string last_chr;
  int64_t block_start = 0;
  while (gzgets(fp, buf, sizeof(buf))) {
    const std::vector<char*> f = split(buf);
    if (f.size() != ncol)
      continue;
    CovRow r;
    r.chr = f[0];
    r.start = std::atoll(f[1]);
    r.end = std::atoll(f[2]);
    // 5 Mb neighbourhoods, restarted on each contig
    if (rows.empty() || r.chr != last_chr || r.start - block_start >= 5000000) {
      ++nblock;
      block_start = r.start;
      last_chr = r.chr;
    }
    rows.push_back(r);
    block.push_back(nblock - 1);
    gc.push_back(num(f[cgc]));
    map.push_back(any_map ? num(f[cmap]) : kNA);
    treads.push_back(num(f[ctr]));
    if (have_normal)
      nreads.push_back(num(f[cnr]));
  }
  gzclose(fp);
  if (rows.empty()) {
    std::cerr << "svaba jabba-cov: no bins in " << in << std::endl;
    exit(EXIT_FAILURE);
  }

  std::vector<const std::vector<double>*> covs{&gc};
  if (any_map)
    covs.push_back(&map);
  std::vector<std::string> notes;
  std::vector<double> tcor = treads, ncor = nreads;
  correctBias(tcor, covs, block, nblock, notes);
  meanNormalize(tcor);
  if (have_normal) {
    correctBias(ncor, covs, block, nblock, notes);
    meanNormalize(ncor);
  }
  for (const auto& s : notes)
    std::cerr << "svaba jabba-cov: " << s << std::endl;
  const std::vector<double> ratio = covRatio(tcor, ncor, have_normal);
  const size_t nfinite = writeCovFile(out, rows, gc, map, any_map, treads, tcor,
				      nreads, ncor, have_normal, ratio);
  std::cerr << "svaba jabba-cov: wrote " << SeqLib::AddCommas(rows.size()) << " bins ("
	    << SeqLib::AddCommas(nfinite) << " with a coverage value) to " << out << std::endl;
}
