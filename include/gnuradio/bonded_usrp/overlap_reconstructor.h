#pragma once

#include <gnuradio/bonded_usrp/api.h>
#include <gnuradio/block.h>
#include <memory>

namespace gr {
namespace bonded_usrp {

/*!
 * \brief Overlap-aware wideband reconstruction block.
 *
 * Takes the two overlapping radio slices (channel 0 of each bonded B210, at
 * rate_in) and reconstructs the contiguous target channel (at rate_out) by
 * aligning and crossfading the shared overlap region and discarding the
 * out-of-band corners.
 *
 * Runtime tuning (environment): BONDED_THREADS (reconstruction threads,
 * default 4), BONDED_PARALLEL=0 (single thread), BONDED_CHUNK (output
 * multiple, default about 0.8 ms of output: 8192 to 65536), BONDED_PROFILE=1
 * (per-second profile on stderr).
 *
 * dc_time_constant > 0 removes the DC of the output, tracked with that time
 * constant (seconds), as a single radio's DC offset correction does for its
 * own centre. Neither radio is tuned to the channel centre, so their DC
 * corrections do not reach it: a transmitter's LO leakage there (a
 * one-radio 802.11 transmitter's) is a tone that an autocorrelation
 * preamble detector takes for a preamble between frames. Only slow
 * changes are followed: leakage offset by a few kHz (a transmitter not
 * locked to the receivers' reference) is not removed. 0 = off.
 *
 *   in0: radio1 slice (tuned at fc + radio1_offset)
 *   in1: radio2 slice (tuned at fc + radio2_offset)
 *   out: reconstructed baseband centered at fc, width target_bw
 */
class BONDED_USRP_API overlap_reconstructor : virtual public gr::block
{
public:
    using sptr = std::shared_ptr<overlap_reconstructor>;

    static sptr make(double rate_in,
                     double rate_out,
                     double target_bw,
                     double overlap_bw,
                     double radio1_offset,
                     double radio2_offset,
                     double dc_time_constant = 0.0);
};

} // namespace bonded_usrp
} // namespace gr
