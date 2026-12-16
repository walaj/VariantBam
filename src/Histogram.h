#ifndef VBAM_HISTOGRAM_H__
#define VBAM_HISTOGRAM_H__

#include <cstdint>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

/** One bin of a Histogram: an inclusive [first, second] range and a count */
class Bin {

  friend class Histogram;

 public:

  /** Construct a new bin with 0 count and range [0,1] */
  Bin() : m_count(0), bounds(0, 1) {}

  /** Output the bin in format "start range, end range, count" */
  friend std::ostream& operator<<(std::ostream &out, const Bin &b) {
    out << b.bounds.first << "," << b.bounds.second << "," << b.m_count;
    return out;
  }

  /** Return the number of counts in this histogram bin */
  uint64_t getCount() const { return m_count; }

  /** Check if this bin contains a value */
  bool contains(int32_t elem) const {
    return elem >= bounds.first && elem <= bounds.second;
  }

 private:
  uint64_t m_count;
  std::pair<int32_t, int32_t> bounds;
};

/** Histogram of integer values with evenly spaced bins.
 *
 * Bins cover [start, end] in steps of width, plus one final overflow
 * bin for everything above end. Values outside the histogram range are
 * counted in the first / last bin rather than being dropped.
 */
class Histogram {

 public:

  /** Construct an empty histogram */
  Histogram() {}

  /** Construct a new histogram with bins spaced evenly */
  Histogram(int32_t start, int32_t end, uint32_t width);

  /** Compact text form: start_end_count,start_end_count,... (non-empty bins only) */
  std::string toFileString() const;

  friend std::ostream& operator<<(std::ostream &out, const Histogram &h) {
    for (const auto& i : h.m_bins)
      out << i << std::endl;
    return out;
  }

  /** Add an element to the histogram */
  void addElem(int32_t elem);

  /** Return the total number of elements in the Histogram */
  uint64_t totalCount() const {
    uint64_t tot = 0;
    for (const auto& i : m_bins)
      tot += i.getCount();
    return tot;
  }

  /** Get count for a histogram bin */
  uint64_t binCount(size_t i) const { return m_bins[i].getCount(); }

  /** Get number of bins in histogram */
  size_t numBins() const { return m_bins.size(); }

  /** Find the index of the bin holding a value (clamped to the first/last bin) */
  size_t retrieveBinID(int32_t elem) const;

 private:

  std::vector<Bin> m_bins;
  std::vector<int32_t> m_ind; // lower bound of each bin, for binary search

};

#endif
