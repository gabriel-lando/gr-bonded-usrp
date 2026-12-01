#pragma once

#include "bonded_receiver.hpp"
#include <gnuradio/bonded_usrp/bonded_source.h>
#include <chrono>
#include <cstddef>
#include <memory>
#include <mutex>
#include <string>
#include <vector>

namespace gr {
namespace bonded_usrp {

class bonded_source_impl : public bonded_source
{
public:
    bonded_source_impl(const std::string& serials_csv,
                       double rate,
                       double freq,
                       double gain,
                       const std::string& clock_source,
                       const std::string& time_source,
                       bool strict_lock,
                       double lock_timeout,
                       double fetch_timeout,
                       const std::string& subdev,
                       const std::string& freq_plan_csv,
                       const std::string& stream_args,
                       const std::string& gain_plan_csv,
                       int outputs_per_radio);

    ~bonded_source_impl() override;

    bool start() override;
    bool stop() override;

    int work(int noutput_items,
             gr_vector_const_void_star& input_items,
             gr_vector_void_star& output_items) override;

private:
    static std::vector<std::string> _parse_serials(const std::string& serials_csv);
    static size_t _check_outputs(int outputs_per_radio);

    std::vector<std::string> _serials;
    size_t _channels_per_device = 2; // output ports per radio (channel 0 [, 1])
    double _rate = 0.0;
    double _fetch_timeout = 1.0;
    // Device time the next block must start at to continue the last one.
    bool _have_next_ts = false;
    double _next_ts = 0.0;

    std::chrono::steady_clock::time_point _last_fetch_log{};

    void _log_fetch_issue(const std::string& reason,
                          int noutput_items,
                          const bonded::bonded_receiver::rx_result* result = nullptr);

    bool _running = false;
    std::mutex _state_mutex;
    std::unique_ptr<bonded::bonded_receiver> _rx;
};

} // namespace bonded_usrp
} // namespace gr
