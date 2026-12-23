#include "JabbaHets.h"

#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <mutex>
#include <sstream>
#include <thread>
#include <unordered_map>

#include <zlib.h>

#include "htslib/hts.h"
#include "SvabaUtils.h"
#include "gzstream.h"

namespace {

std::string commas(uint64_t n) {
  std::string s = std::to_string(n);
  for (int i = static_cast<int>(s.size()) - 3; i > 0; i -= 3)
    s.insert(i, ",");
  return s;
}

// one whole line of a (possibly gzipped) text file, without the line end
bool readLine(gzFile fp, std::string& line) {
  line.clear();
  char buf[65536];
  while (gzgets(fp, buf, sizeof(buf))) {
    const size_t n = std::strlen(buf);
    line.append(buf, n);
    if (n > 0 && buf[n - 1] == '\n') {
      while (!line.empty() && (line.back() == '\n' || line.back() == '\r'))
	line.pop_back();
      return true;
    }
  }
  return !line.empty();
}

// first `want` tab-separated fields of a line
size_t firstFields(const std::string& line, size_t want, std::string* out) {
  size_t n = 0, a = 0;
  while (n < want && a <= line.size()) {
    size_t b = line.find('\t', a);
    if (b == std::string::npos)
      b = line.size();
    out[n++].assign(line, a, b - a);
    a = b + 1;
  }
  return n;
}

bool allDigits(const std::string& s) {
  if (s.empty())
    return false;
  for (char c : s)
    if (c < '0' || c > '9')
      return false;
  return true;
}

// htslib 4-bit code of a single A/C/G/T base, else 0
uint8_t baseCode(const std::string& s) {
  if (s.size() != 1)
    return 0;
  switch (s[0]) {
  case 'A': case 'a': return 1;
  case 'C': case 'c': return 2;
  case 'G': case 'g': return 4;
  case 'T': case 't': return 8;
  default: return 0;
  }
}

char baseChar(uint8_t code) {
  switch (code) {
  case 1: return 'A';
  case 2: return 'C';
  case 4: return 'G';
  case 8: return 'T';
  default: return 'N';
  }
}

} // namespace

void JabbaHets::assignSlots(const std::vector<std::string>& prefixes,
			    std::map<std::string, int>& slot,
			    std::vector<std::string>& tumors, bool& have_normal) {
  slot.clear();
  tumors.clear();
  have_normal = false;
  std::vector<std::string> pf(prefixes);
  std::sort(pf.begin(), pf.end());
  bool any_tumor = false;
  for (const auto& p : pf)
    any_tumor = any_tumor || p.empty() || p[0] != 'n';
  for (const auto& p : pf) {
    if (any_tumor && !p.empty() && p[0] == 'n') {
      have_normal = true;
    } else {
      slot[p] = static_cast<int>(tumors.size());
      tumors.push_back(p);
    }
  }
  if (have_normal)
    for (const auto& p : pf)
      if (!slot.count(p))
	slot[p] = static_cast<int>(tumors.size());
}

JabbaHets::JabbaHets(const std::vector<std::string>& chrname,
		     const std::vector<int32_t>& chrlen,
		     const std::vector<std::string>& prefixes)
  : chrname_(chrname), chrlen_(chrlen) {
  assignSlots(prefixes, slot_, tumors_, have_normal_);
  first_.assign(chrname_.size() + 1, 0);
  boff_.assign(chrname_.size() + 1, 0);
}

bool JabbaHets::loadSites(const std::string& file, std::string& msg) {

  gzFile fp = gzopen(file.c_str(), "rb");
  if (!fp) {
    msg = "could not open " + file;
    return false;
  }
  std::unordered_map<std::string, int32_t> id;
  for (size_t i = 0; i < chrname_.size(); ++i)
    id[chrname_[i]] = static_cast<int32_t>(i);

  struct Site {
    int32_t chr, pos;
    uint8_t ref, alt;
    bool operator<(const Site& o) const {
      if (chr != o.chr) return chr < o.chr;
      if (pos != o.pos) return pos < o.pos;
      if (ref != o.ref) return ref < o.ref;
      return alt < o.alt;
    }
    bool operator==(const Site& o) const {
      return chr == o.chr && pos == o.pos && ref == o.ref && alt == o.alt;
    }
  };
  std::vector<Site> sites;

  // 1 = VCF (CHROM, 1-based POS, ID, REF, ALT); 2 = BED-like (chrom, 0-based
  // start, end, ref, alt). A VCF header settles it; without one, a numeric
  // third column means BED-like.
  int mode = 0;
  size_t nrec = 0, nnotsnp = 0, nskip_chr = 0, nbad = 0;
  std::string line, f[5], last_name;
  int32_t last_id = -1;
  while (readLine(fp, line)) {
    if (line.empty())
      continue;
    if (line[0] == '#') {
      if (line.compare(0, 16, "##fileformat=VCF") == 0 || line.compare(0, 6, "#CHROM") == 0)
	mode = 1;
      continue;
    }
    if (line.compare(0, 5, "track") == 0 || line.compare(0, 7, "browser") == 0)
      continue;
    if (firstFields(line, 5, f) < 5) {
      ++nbad;
      continue;
    }
    if (mode == 0)
      mode = allDigits(f[2]) ? 2 : 1;
    if (!allDigits(f[1])) { // also skips a column-header line
      ++nbad;
      continue;
    }
    ++nrec;
    const long long p = std::atoll(f[1].c_str()) - (mode == 1 ? 1 : 0);
    if (mode == 2 && (!allDigits(f[2]) || std::atoll(f[2].c_str()) != p + 1)) {
      ++nnotsnp; // not a single-base interval
      continue;
    }
    const uint8_t r = baseCode(f[3]), a = baseCode(f[4]);
    if (r == 0 || a == 0 || r == a) {
      ++nnotsnp; // indel, several ALT alleles, no ALT, or a non-ACGT base
      continue;
    }
    if (last_id == -1 || last_name != f[0]) {
      last_name = f[0];
      auto it = id.find(last_name);
      if (it == id.end()) // try the other "chr" convention
	it = id.find(last_name.compare(0, 3, "chr") == 0 ? last_name.substr(3)
		     : "chr" + last_name);
      last_id = it == id.end() ? -2 : it->second;
    }
    if (last_id < 0 || p < 0 || p >= chrlen_[last_id]) {
      ++nskip_chr;
      continue;
    }
    sites.push_back({last_id, static_cast<int32_t>(p), r, a});
  }
  gzclose(fp);

  std::sort(sites.begin(), sites.end());
  const size_t before = sites.size();
  sites.erase(std::unique(sites.begin(), sites.end()), sites.end());
  const size_t ndup = before - sites.size();

  if (sites.empty()) {
    msg = "no usable SNP sites in " + file +
      " (need a VCF, or chrom / 0-based start / end / ref / alt, of biallelic "
      "single-base sites on contigs of the BAM)";
    return false;
  }
  if (sites.size() > 0xFFFFFFF0ull / 2) {
    msg = "too many sites in " + file;
    return false;
  }

  const size_t n = sites.size();
  pos_.resize(n);
  ref_.resize(n);
  alt_.resize(n);
  std::fill(first_.begin(), first_.end(), 0);
  for (size_t i = 0; i < n; ++i) {
    pos_[i] = sites[i].pos;
    ref_[i] = sites[i].ref;
    alt_[i] = sites[i].alt;
    ++first_[sites[i].chr + 1];
  }
  for (size_t c = 0; c < chrname_.size(); ++c)
    first_[c + 1] += first_[c];

  // lookup buckets, only for contigs that have sites
  size_t nb = 0;
  for (size_t c = 0; c < chrname_.size(); ++c) {
    boff_[c] = nb;
    if (first_[c + 1] > first_[c])
      nb += (static_cast<size_t>(chrlen_[c]) >> kShift) + 1;
  }
  boff_[chrname_.size()] = nb;
  bucket_.assign(nb, 0);
  size_t ncontig = 0;
  for (size_t c = 0; c < chrname_.size(); ++c) {
    if (first_[c + 1] == first_[c])
      continue;
    ++ncontig;
    size_t i = first_[c];
    const size_t nbc = (static_cast<size_t>(chrlen_[c]) >> kShift) + 1;
    for (size_t b = 0; b < nbc; ++b) {
      while (i < first_[c + 1] && static_cast<size_t>(pos_[i]) < (b << kShift))
	++i;
      bucket_[boff_[c] + b] = static_cast<uint32_t>(i);
    }
  }

  counts_.clear();
  counts_.resize(tumors_.size() + (have_normal_ ? 1 : 0));
  for (auto& c : counts_) {
    c.reset(new std::atomic<uint32_t>[2 * n]);
    for (size_t i = 0; i < 2 * n; ++i)
      c[i].store(0, std::memory_order_relaxed);
  }

  std::ostringstream os;
  os << "read " << commas(n) << " SNP sites on " << ncontig << " contigs from " << file;
  if (nnotsnp)
    os << " (" << commas(nnotsnp) << " records that are not biallelic single-base SNPs left out)";
  if (nskip_chr)
    os << " (" << commas(nskip_chr) << " on contigs not in the BAM)";
  if (ndup)
    os << " (" << commas(ndup) << " duplicates)";
  if (nbad)
    os << " (" << commas(nbad) << " unparseable lines skipped)";
  (void)nrec;
  msg = os.str();
  return true;
}

void JabbaHets::setCovered(std::vector<Interval> cores) {
  std::sort(cores.begin(), cores.end(), [](const Interval& a, const Interval& b) {
    return a.chr != b.chr ? a.chr < b.chr : (a.start != b.start ? a.start < b.start : a.end < b.end);
  });
  covered_.clear();
  for (const auto& c : cores) {
    if (c.end <= c.start)
      continue;
    if (!covered_.empty() && covered_.back().chr == c.chr && c.start <= covered_.back().end)
      covered_.back().end = std::max(covered_.back().end, c.end);
    else
      covered_.push_back(c);
  }
}

bool JabbaHets::complete(int32_t chr, int32_t pos) const {
  // last stretch starting at or left of pos
  auto it = std::upper_bound(covered_.begin(), covered_.end(), pos,
			     [chr](int32_t p, const Interval& iv) {
			       return chr != iv.chr ? chr < iv.chr : p < iv.start;
			     });
  if (it == covered_.begin())
    return false;
  --it;
  if (it->chr != chr || pos >= it->end)
    return false;
  return it->start == 0 || pos - it->start >= kPad;
}

bool JabbaHets::write(const std::string& id, bool all_sites, std::string& msg) const {

  if (pos_.empty()) {
    msg = "no sites loaded; hets not written";
    return false;
  }
  if (!have_normal_ || tumors_.empty()) {
    msg = "needs a tumor and a normal BAM; hets not written";
    return false;
  }
  const size_t nt = tumors_.size();
  const std::atomic<uint32_t>* ncnt = counts_[nt].get();

  // sites that go in the file, the same for every tumor
  std::vector<uint32_t> keep;
  size_t nincomplete = 0;
  for (size_t c = 0; c + 1 < first_.size(); ++c) {
    for (size_t i = first_[c]; i < first_[c + 1]; ++i) {
      if (!complete(static_cast<int32_t>(c), pos_[i])) {
	++nincomplete;
	continue;
      }
      if (!all_sites &&
	  (ncnt[2 * i].load(std::memory_order_relaxed) == 0 ||
	   ncnt[2 * i + 1].load(std::memory_order_relaxed) == 0))
	continue;
      keep.push_back(static_cast<uint32_t>(i));
    }
  }

  auto frac = [](std::ostream& o, uint32_t a, uint32_t b) {
    if (a + b == 0)
      o << "NA";
    else
      o << static_cast<double>(a) / (static_cast<double>(a) + b);
  };

  std::ostringstream summary;
  for (size_t t = 0; t < nt; ++t) {
    const std::string file = nt == 1 ? id + ".jabba.hets.txt.gz"
      : id + "." + tumors_[t] + ".jabba.hets.txt.gz";
    const std::atomic<uint32_t>* tcnt = counts_[t].get();
    ogzstream os;
    svabaUtils::fopen(file, os);
    // the columns of hetpileups' sites.txt, in its order
    os << "seqnames\tstart\tend\tTumor_Seq_Allele1\tReference_Allele"
       << "\tref.count.t\talt.count.t\tref.count.n\talt.count.n"
       << "\talt.frac.t\tref.frac.t\talt.frac.n\tref.frac.n\n";
    size_t c = 0;
    for (const uint32_t i : keep) {
      while (i >= first_[c + 1])
	++c;
      const uint32_t rt = tcnt[2 * i].load(std::memory_order_relaxed);
      const uint32_t at = tcnt[2 * i + 1].load(std::memory_order_relaxed);
      const uint32_t rn = ncnt[2 * i].load(std::memory_order_relaxed);
      const uint32_t an = ncnt[2 * i + 1].load(std::memory_order_relaxed);
      os << chrname_[c] << '\t' << pos_[i] + 1 << '\t' << pos_[i] + 1 << '\t'
	 << baseChar(alt_[i]) << '\t' << baseChar(ref_[i]) << '\t'
	 << rt << '\t' << at << '\t' << rn << '\t' << an << '\t';
      frac(os, at, rt); os << '\t';
      frac(os, rt, at); os << '\t';
      frac(os, an, rn); os << '\t';
      frac(os, rn, an); os << '\n';
    }
    os.close();
    summary << "wrote " << commas(keep.size())
	    << (all_sites ? " sites" : " sites where the normal shows both alleles")
	    << " (of " << commas(pos_.size() - nincomplete) << " read in full) for "
	    << tumors_[t] << " to " << file << '\n';
  }
  msg = summary.str();
  if (!msg.empty() && msg.back() == '\n')
    msg.pop_back();
  return true;
}

// ---------------------------------------------------------------------------
// `svaba jabba-hets`: the pileup alone, for BAMs of a run that already exists
// ---------------------------------------------------------------------------

namespace {

void hetsUsage() {
  std::cerr <<
    "\nUsage: svaba jabba-hets -t TUMOR.bam [-t ...] -n NORMAL.bam [-n ...] -s SITES -a ID [options]\n\n"
    "  Count REF and ALT reads at known SNP sites in tumor and normal BAMs and\n"
    "  write the hets file JaBbA takes (jba ... --hets FILE). The same counting\n"
    "  as `svaba run --jabba-hets`, without the variant calling: use it to get\n"
    "  hets for BAMs of an svaba run that already exists.\n\n"
    "  Counting follows mskilab's hetpileups: every mapped record covering a\n"
    "  site counts (duplicates, secondary and supplementary alignments\n"
    "  included, any MAPQ, both mates of a pair), for bases of quality >= 20.\n"
    "  No depth cap is applied.\n\n"
    "  -t, --tumor-bam FILE   Tumor BAM; repeat for several tumors (t001, t002, ...\n"
    "                         in the order given). One output file per tumor.\n"
    "  -n, --normal-bam FILE  Normal BAM; repeat to pool several. Required: JaBbA\n"
    "                         picks the heterozygous sites from the normal counts.\n"
    "  -s, --sites FILE       Biallelic SNP sites, e.g. hapmap_3.3.hg38.vcf.gz: a VCF,\n"
    "                         or chrom / 0-based start / end / ref / alt. May be\n"
    "                         gzipped. Contig names may differ by a \"chr\" prefix.\n"
    "  -a, --id-string ID     Output prefix: ID.jabba.hets.txt.gz with one tumor,\n"
    "                         ID.t001.jabba.hets.txt.gz, ... with several.\n"
    "  -p, --threads N        Threads [1]\n"
    "  -k, --region REG       Only this region (chr, chr:start-end, or a BED file);\n"
    "                         repeatable. Default: every contig that has sites.\n"
    "  -G, --reference FILE   Reference FASTA (only needed for CRAM input)\n"
    "      --all-sites        Write every site, not only those where the normal\n"
    "                         shows both alleles\n"
    "  -h, --help\n\n";
}

struct HetsJob {
  int32_t chr, start, end; // read starts [start, end) on one contig
};

} // namespace

void runJabbaHets(int argc, char** argv) {

  std::vector<std::string> tumors, normals, regions;
  std::string sites, id, ref;
  int threads = 1;
  bool all_sites = false, bad = false, help = false;
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    auto val = [&](std::string& dst) {
      if (i + 1 < argc) dst = argv[++i]; else bad = true;
    };
    std::string v;
    if (a == "-t" || a == "--tumor-bam") { val(v); tumors.push_back(v); }
    else if (a == "-n" || a == "--normal-bam") { val(v); normals.push_back(v); }
    else if (a == "-s" || a == "--sites") val(sites);
    else if (a == "-a" || a == "--id-string") val(id);
    else if (a == "-G" || a == "--reference") val(ref);
    else if (a == "-k" || a == "--region") { val(v); regions.push_back(v); }
    else if (a == "-p" || a == "--threads") { val(v); threads = std::atoi(v.c_str()); }
    else if (a == "--all-sites") all_sites = true;
    else if (a == "-h" || a == "--help") help = true;
    else { std::cerr << "svaba jabba-hets: unknown argument " << a << std::endl; bad = true; }
  }
  if (help || argc <= 1) {
    hetsUsage();
    exit(EXIT_SUCCESS);
  }
  if (bad || tumors.empty() || normals.empty() || sites.empty() || id.empty()) {
    if (!bad)
      std::cerr << "svaba jabba-hets: need at least one -t, one -n, -s and -a" << std::endl;
    hetsUsage();
    exit(EXIT_FAILURE);
  }
  threads = std::max(1, threads);

  // BAMs with the prefixes `svaba run` would give them
  std::vector<std::string> bams, prefixes;
  auto pfx = [](char c, size_t k) {
    char buf[16];
    std::snprintf(buf, sizeof(buf), "%c%03zu", c, k);
    return std::string(buf);
  };
  for (size_t k = 0; k < tumors.size(); ++k) { bams.push_back(tumors[k]); prefixes.push_back(pfx('t', k + 1)); }
  for (size_t k = 0; k < normals.size(); ++k) { bams.push_back(normals[k]); prefixes.push_back(pfx('n', k + 1)); }

  auto die = [](const std::string& m) {
    std::cerr << "svaba jabba-hets: " << m << std::endl;
    exit(EXIT_FAILURE);
  };
  auto openBam = [&](const std::string& path, sam_hdr_t** hdr) {
    samFile* fp = sam_open(path.c_str(), "r");
    if (!fp)
      die("could not open " + path);
    if (!ref.empty() && hts_set_fai_filename(fp, ref.c_str()) != 0)
      die("could not use reference " + ref);
    sam_hdr_t* h = sam_hdr_read(fp);
    if (!h)
      die("could not read the header of " + path);
    if (hdr) *hdr = h; else sam_hdr_destroy(h);
    return fp;
  };

  // header of the first BAM defines the contigs
  std::vector<sam_hdr_t*> hdrs(bams.size(), nullptr);
  std::vector<hts_idx_t*> idx(bams.size(), nullptr);
  for (size_t b = 0; b < bams.size(); ++b) {
    samFile* fp = openBam(bams[b], &hdrs[b]);
    idx[b] = sam_index_load(fp, bams[b].c_str());
    if (!idx[b])
      die("no index for " + bams[b]);
    sam_close(fp);
  }
  std::vector<std::string> chrname;
  std::vector<int32_t> chrlen;
  for (int i = 0; i < sam_hdr_nref(hdrs[0]); ++i) {
    chrname.push_back(sam_hdr_tid2name(hdrs[0], i));
    chrlen.push_back(static_cast<int32_t>(sam_hdr_tid2len(hdrs[0], i)));
  }

  JabbaHets hets(chrname, chrlen, prefixes);
  std::string msg;
  if (!hets.loadSites(sites, msg))
    die(msg);
  std::cerr << "svaba jabba-hets: " << msg << std::endl;

  // every BAM must name the contigs that have sites the same way
  for (size_t b = 1; b < bams.size(); ++b)
    for (size_t c = 0; c < chrname.size(); ++c) {
      if (!hets.hasSites(static_cast<int32_t>(c)))
	continue;
      if (static_cast<int>(c) >= sam_hdr_nref(hdrs[b]) ||
	  chrname[c] != sam_hdr_tid2name(hdrs[b], c) ||
	  chrlen[c] != static_cast<int32_t>(sam_hdr_tid2len(hdrs[b], c)))
	die("contig " + chrname[c] + " differs between " + bams[0] + " and " + bams[b] +
	    "; the BAMs must be aligned to the same reference");
    }

  // read starts to read: all of each contig that has sites, or the regions asked for
  std::vector<JabbaHets::Interval> want;
  if (regions.empty()) {
    for (size_t c = 0; c < chrname.size(); ++c)
      if (hets.hasSites(static_cast<int32_t>(c)))
	want.push_back({static_cast<int32_t>(c), 0, chrlen[c]});
  } else {
    auto add = [&](int tid, int64_t s, int64_t e) {
      // read from kPad left of the region, so every site in it is complete
      s = std::max<int64_t>(0, s - JabbaHets::kPad);
      e = std::min<int64_t>(e, chrlen[tid]);
      if (e > s)
	want.push_back({tid, static_cast<int32_t>(s), static_cast<int32_t>(e)});
    };
    for (const auto& r : regions) {
      std::ifstream bed(r);
      if (bed.good()) {
	std::string line;
	while (std::getline(bed, line)) {
	  std::istringstream ls(line);
	  std::string chr;
	  long long s, e;
	  if (!(ls >> chr >> s >> e))
	    continue;
	  const int tid = sam_hdr_name2tid(hdrs[0], chr.c_str());
	  if (tid >= 0)
	    add(tid, s, e);
	}
      } else {
	int tid = -1;
	hts_pos_t s = 0, e = 0;
	if (!sam_parse_region(hdrs[0], r.c_str(), &tid, &s, &e, 0) || tid < 0)
	  die("could not read region " + r);
	add(tid, s, e);
      }
    }
    if (want.empty())
      die("no usable region");
  }
  hets.setCovered(want);

  // tile into jobs; trim each stretch to where it has sites
  const int32_t kJob = 2000000;
  std::vector<HetsJob> jobs;
  {
    std::vector<JabbaHets::Interval> merged(want);
    std::sort(merged.begin(), merged.end(), [](const JabbaHets::Interval& a, const JabbaHets::Interval& b) {
      return a.chr != b.chr ? a.chr < b.chr : a.start < b.start;
    });
    std::vector<JabbaHets::Interval> m2;
    for (const auto& c : merged) {
      if (!m2.empty() && m2.back().chr == c.chr && c.start <= m2.back().end)
	m2.back().end = std::max(m2.back().end, c.end);
      else
	m2.push_back(c);
    }
    for (const auto& c : m2) {
      if (!hets.hasSites(c.chr))
	continue;
      // no read starting left of (first site - kPad) or right of the last site matters
      const int32_t s = std::max(c.start, hets.firstSite(c.chr) - JabbaHets::kPad);
      const int32_t e = std::min(c.end, hets.lastSite(c.chr) + 1);
      for (int32_t p = std::max(0, s); p < e; p += kJob)
	jobs.push_back({c.chr, p, std::min(e, p + kJob)});
    }
  }
  if (jobs.empty())
    die("no sites in the regions asked for");

  std::vector<int> slot(bams.size());
  for (size_t b = 0; b < bams.size(); ++b)
    slot[b] = hets.sampleOf(prefixes[b]);

  std::cerr << "svaba jabba-hets: counting in " << bams.size() << " BAMs ("
	    << tumors.size() << " tumor, " << normals.size() << " normal) over "
	    << jobs.size() << " windows on " << threads << " threads" << std::endl;

  std::atomic<size_t> next(0), done(0);
  std::atomic<bool> failed(false);
  std::mutex err_mu;
  std::string err;
  auto work = [&]() {
    std::vector<samFile*> fps(bams.size(), nullptr);
    bam1_t* rec = bam_init1();
    for (;;) {
      const size_t j = next.fetch_add(1);
      if (j >= jobs.size() || failed.load())
	break;
      const HetsJob& job = jobs[j];
      for (size_t b = 0; b < bams.size() && !failed.load(); ++b) {
	if (!fps[b])
	  fps[b] = openBam(bams[b], nullptr);
	hts_itr_t* it = sam_itr_queryi(idx[b], job.chr, job.start, job.end);
	int r = -1;
	if (it) {
	  while ((r = sam_itr_next(fps[b], it, rec)) >= 0)
	    hets.count(slot[b], rec, job.start, job.end);
	  hts_itr_destroy(it);
	}
	if (!it || r < -1) {
	  std::lock_guard<std::mutex> lk(err_mu);
	  err = "error reading " + bams[b] + " on " + chrname[job.chr];
	  failed.store(true);
	}
      }
      const size_t d = done.fetch_add(1) + 1;
      if (d % std::max<size_t>(1, jobs.size() / 20) == 0)
	std::cerr << "svaba jabba-hets: " << d << " of " << jobs.size() << " windows" << std::endl;
    }
    bam_destroy1(rec);
    for (samFile* fp : fps)
      if (fp)
	sam_close(fp);
  };
  std::vector<std::thread> pool;
  for (int t = 1; t < threads; ++t)
    pool.emplace_back(work);
  work();
  for (auto& t : pool)
    t.join();
  if (failed.load())
    die(err);

  const bool ok = hets.write(id, all_sites, msg);
  std::istringstream ms(msg);
  for (std::string l; std::getline(ms, l); )
    std::cerr << "svaba jabba-hets: " << l << std::endl;
  for (size_t b = 0; b < bams.size(); ++b) {
    hts_idx_destroy(idx[b]);
    sam_hdr_destroy(hdrs[b]);
  }
  if (!ok)
    exit(EXIT_FAILURE);
}
