#include "Histogram.h"

#include <algorithm>
#include <sstream>
#include <stdexcept>

static const int32_t OVERFLOW_BIN_END = 250000000;

Histogram::Histogram(int32_t start, int32_t end, uint32_t width)
{

  if (end < start || width == 0)
    throw std::invalid_argument("Histogram: need end >= start and width > 0");

  Bin bin;
  bin.bounds.first = start;

  int64_t next_end = (int64_t)start + width - 1; // -1 because width=1 is bound.first = bounds.second

  while (next_end < end)
    {
      // finish this bin
      bin.bounds.second = (int32_t)next_end;
      m_bins.push_back(bin);
      m_ind.push_back(bin.bounds.first); // make the index for the lower bound

      // start a new one
      bin.bounds.first = (int32_t)next_end + 1;
      next_end += width;
    }

  // finish the last regular bin
  bin.bounds.second = end;
  m_bins.push_back(bin);
  m_ind.push_back(bin.bounds.first);

  // add a final overflow bin for everything above end. Its upper bound is
  // nominal (kept for output compatibility); larger values still land here.
  if (end < OVERFLOW_BIN_END) {
    bin.bounds.first = end + 1;
    bin.bounds.second = OVERFLOW_BIN_END;
    m_bins.push_back(bin);
    m_ind.push_back(bin.bounds.first);
  }

}

void Histogram::addElem(int32_t elem) {
  if (m_bins.empty())
    return;
  ++m_bins[retrieveBinID(elem)].m_count;
}

std::string Histogram::toFileString() const {
  std::stringstream ss;
  for (const auto& i : m_bins)
    if (i.m_count)
      ss << i.bounds.first << "_" << i.bounds.second << "_" << i.m_count << ",";
  std::string out = ss.str();
  if (!out.empty())
    out.pop_back(); // trim off last comma
  return out;
}

size_t Histogram::retrieveBinID(int32_t elem) const {

  // values outside of the histogram are clamped to the edge bins
  if (m_bins.empty() || elem <= m_bins.front().bounds.second)
    return 0;
  if (elem >= m_bins.back().bounds.first)
    return m_bins.size() - 1;

  // binary search on the lower bounds
  std::vector<int32_t>::const_iterator it = std::upper_bound(m_ind.begin(), m_ind.end(), elem);
  return (it - m_ind.begin()) - 1;
}
