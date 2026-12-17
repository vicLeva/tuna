#pragma once

// Thread-safe batched KFF output writer.
//
// Encoding: A=0, C=1, G=2, T=3. KFF left-pads a partial first byte.
// Flags: unique=true and canonical reflects Tuna's -b setting.
// Counts use the smallest lossless 1-4 byte big-endian width per raw section.
//
// With max=1, each raw-section block has a fixed representation:
//
//     ceil(k / 4) sequence bytes + data_size count bytes
//
// There is no per-block k-mer-count field. Build complete interleaved batches
// in the counting threads and pass them directly to Kff_file::write(), avoiding
// two API calls and two buffered copies for every individual k-mer.
//
// The file is written by one background thread. write_batch() copies the
// batch into a pooled buffer and queues it, so a counting thread no longer
// waits for the disk while it holds a lock: on Tara (~200 GB of KFF) the
// workers used to spend about a third of phase 2 queued on that lock. At most
// MAX_QUEUED buffers (64 MB) wait; past that write_batch() blocks, which is
// the back-pressure when the disk is the bottleneck.

#include "kff_io.hpp"

#include <condition_variable>
#include <cstdint>
#include <cstring>
#include <deque>
#include <exception>
#include <mutex>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

class KffOutput {
public:
    explicit KffOutput(const std::string& path, uint16_t k, bool canonical)
        : file_(path, "w"), k_(k), kbytes_((k + 3) / 4)
    {
        // Tuna already submits megabyte-scale batches. Keep only the library's
        // small header buffer so record payloads go directly to the file
        // stream instead of being copied through a second 1 MB buffer.
        file_.max_buffer_size = file_.buffer_size;
        file_.write_encoding(0, 1, 2, 3);  // A=0 C=1 G=2 T=3
        file_.set_uniqueness(true);
        file_.set_canonicity(canonical);
        file_.write_metadata(0, nullptr);
        writer_ = std::thread([this] { writer_loop(); });
    }

    ~KffOutput()
    {
        try { close(); } catch (...) {}
    }

    // records contains n_kmers complete raw-section records.
    void write_batch(
        const uint8_t* records,
        size_t n_kmers,
        uint8_t count_bytes)
    {
        if (n_kmers == 0) return;
        const size_t bytes = n_kmers * (kbytes_ + count_bytes);
        std::vector<uint8_t> buf;
        {
            std::unique_lock<std::mutex> lk(mutex_);
            space_.wait(lk, [this] { return queued_ < MAX_QUEUED || error_; });
            if (error_) std::rethrow_exception(error_);
            ++queued_;
            if (!free_.empty()) { buf = std::move(free_.back()); free_.pop_back(); }
        }
        buf.resize(bytes);
        std::memcpy(buf.data(), records, bytes);
        {
            std::lock_guard<std::mutex> lk(mutex_);
            jobs_.push_back(Job{std::move(buf), n_kmers, count_bytes});
        }
        work_.notify_one();
    }

    void close() {
        if (closed_) return;
        closed_ = true;
        {
            std::lock_guard<std::mutex> lk(mutex_);
            stop_ = true;
        }
        work_.notify_one();
        if (writer_.joinable()) writer_.join();
        if (error_) std::rethrow_exception(error_);
        if (!raw_) start_section(4);
        if (raw_) {
            raw_->close();
            delete raw_;
            raw_ = nullptr;
        }
    }

private:
    static constexpr size_t MAX_QUEUED = 64;

    struct Job {
        std::vector<uint8_t> buf;
        size_t               n_kmers;
        uint8_t              count_bytes;
    };

    // Only this thread touches file_ and raw_ until close() has joined it.
    void writer_loop()
    {
        for (;;) {
            Job job;
            {
                std::unique_lock<std::mutex> lk(mutex_);
                work_.wait(lk, [this] { return stop_ || !jobs_.empty(); });
                if (jobs_.empty()) return;   // stop_ and drained
                job = std::move(jobs_.front());
                jobs_.pop_front();
            }
            if (!error_) {
                try {
                    if (job.count_bytes != count_bytes_) start_section(job.count_bytes);
                    file_.write(job.buf.data(), job.buf.size());
                    raw_->nb_blocks += job.n_kmers;
                } catch (...) {
                    std::lock_guard<std::mutex> lk(mutex_);
                    error_ = std::current_exception();
                }
            }
            {
                std::lock_guard<std::mutex> lk(mutex_);
                --queued_;
                free_.push_back(std::move(job.buf));
            }
            space_.notify_all();
        }
    }

    void start_section(uint8_t count_bytes) {
        if (count_bytes < 1 || count_bytes > 4)
            throw std::invalid_argument("KFF count width must be in [1,4]");
        if (raw_) {
            raw_->close();
            delete raw_;
            raw_ = nullptr;
        }

        Section_GV gv(&file_);
        gv.write_var("k", k_);
        gv.write_var("max", 1);
        gv.write_var("data_size", count_bytes);
        gv.close();

        raw_ = new Section_Raw(&file_);
        count_bytes_ = count_bytes;
    }

    Kff_file     file_;
    Section_Raw* raw_ = nullptr;
    std::mutex   mutex_;
    std::condition_variable          work_, space_;
    std::deque<Job>                  jobs_;
    std::vector<std::vector<uint8_t>> free_;
    size_t                           queued_ = 0;
    bool                             stop_ = false;
    std::exception_ptr               error_;
    std::thread                      writer_;
    uint16_t     k_;
    size_t       kbytes_;
    uint8_t      count_bytes_ = 0;
    bool         closed_ = false;
};
