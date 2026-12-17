#pragma once

// GzReader - sequential gzip decompression behind one small interface, used by
// GzInput and AsyncGzInput (seq_source.hpp):
//
//   GzReader r;
//   if (!r.open(path)) error(r.error());
//   long n = r.read(buf, cap);   // > 0 bytes, 0 at end of file, < 0 on error
//
// Two back ends, chosen at build time:
//   - zlib (default): gzread, whatever zlib the build links (zlib-ng in compat
//     mode by default, see CMakeLists.txt). Reads non-gzip files unchanged.
//   - ISA-L (TUNA_USE_ISAL): isal_inflate, about 1.4-1.5x faster than zlib-ng
//     on the paper's fastq.gz (one thread, 760 vs 530 MB/s on human3). Handles
//     multi-member files (bgzip, concatenated gzip) and, like gzread, passes a
//     file that does not start with the gzip magic through unchanged.

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

#ifdef TUNA_USE_ISAL
#  include <igzip_lib.h>
#else
#  include <zlib.h>
#endif

#ifndef TUNA_USE_ISAL

class GzReader {
    gzFile      gz_ = nullptr;
    std::string err_;
    std::string path_;

public:
    static constexpr const char* backend = "zlib";

    GzReader() = default;
    ~GzReader() { close(); }
    GzReader(const GzReader&) = delete;
    GzReader& operator=(const GzReader&) = delete;

    bool open(const std::string& path, size_t buffer = 1u << 20)
    {
        path_ = path;
        gz_ = gzopen(path.c_str(), "rb");
        if (!gz_) { err_ = "Cannot open: " + path; return false; }
        gzbuffer(gz_, static_cast<unsigned>(buffer));
        return true;
    }

    long read(uint8_t* dst, size_t cap)
    {
        const int n = gzread(gz_, dst, static_cast<unsigned>(cap));
        if (n < 0) {
            int errnum = 0;
            const char* msg = gzerror(gz_, &errnum);
            err_ = msg ? msg : "gzip decompression failed";
        } else if (n == 0) {
            // gzread treats a premature end of file as a soft error: it returns
            // the bytes it decoded, then 0, with Z_BUF_ERROR left in gzerror.
            int errnum = Z_OK;
            gzerror(gz_, &errnum);
            if (errnum == Z_BUF_ERROR) {
                err_ = "Truncated gzip file: " + path_;
                return -1;
            }
        }
        return n;
    }

    const std::string& error() const noexcept { return err_; }

    void close() noexcept
    {
        if (gz_) { gzclose(gz_); gz_ = nullptr; }
    }
};

#else  // TUNA_USE_ISAL

class GzReader {
    FILE*                 f_ = nullptr;
    std::vector<uint8_t>  in_;
    inflate_state         st_{};
    std::string           err_;
    std::string           path_;
    bool                  raw_ = false;   // not gzip: copy bytes through
    bool                  eof_ = false;   // decompressed stream exhausted

    // Refill the input buffer, keeping any bytes isal_inflate has not consumed.
    bool fill()
    {
        if (st_.avail_in && st_.next_in != in_.data())
            std::memmove(in_.data(), st_.next_in, st_.avail_in);
        const size_t got = std::fread(in_.data() + st_.avail_in, 1,
                                      in_.size() - st_.avail_in, f_);
        if (got == 0 && std::ferror(f_)) { err_ = "Cannot read: " + path_; return false; }
        st_.next_in = in_.data();
        st_.avail_in += static_cast<uint32_t>(got);
        return got != 0;
    }

    void start_member()
    {
        isal_inflate_reset(&st_);
        st_.crc_flag = ISAL_GZIP;
    }

public:
    static constexpr const char* backend = "isa-l";

    GzReader() = default;
    ~GzReader() { close(); }
    GzReader(const GzReader&) = delete;
    GzReader& operator=(const GzReader&) = delete;

    bool open(const std::string& path, size_t buffer = 1u << 20)
    {
        path_ = path;
        f_ = std::fopen(path.c_str(), "rb");
        if (!f_) { err_ = "Cannot open: " + path; return false; }
        in_.resize(buffer < (64u << 10) ? (64u << 10) : buffer);
        isal_inflate_init(&st_);
        st_.crc_flag = ISAL_GZIP;
        st_.next_in = in_.data();
        st_.avail_in = 0;
        if (!fill() && !err_.empty()) return false;
        raw_ = !(st_.avail_in >= 2 && in_[0] == 0x1f && in_[1] == 0x8b);
        return true;
    }

    long read(uint8_t* dst, size_t cap)
    {
        if (raw_) {
            size_t n = 0;
            if (st_.avail_in) {
                n = st_.avail_in < cap ? st_.avail_in : cap;
                std::memcpy(dst, st_.next_in, n);
                st_.next_in += n;
                st_.avail_in -= static_cast<uint32_t>(n);
            }
            if (n < cap) n += std::fread(dst + n, 1, cap - n, f_);
            if (n == 0 && std::ferror(f_)) { err_ = "Cannot read: " + path_; return -1; }
            return static_cast<long>(n);
        }

        size_t produced = 0;
        while (produced < cap && !eof_) {
            if (st_.avail_in == 0 && !fill()) {
                if (!err_.empty()) return -1;
                // End of file: fine between members, truncated inside one.
                if (st_.block_state != ISAL_BLOCK_FINISH && st_.total_out != 0) {
                    err_ = "Truncated gzip file: " + path_;
                    return -1;
                }
                eof_ = true;
                break;
            }
            st_.next_out  = dst + produced;
            st_.avail_out = static_cast<uint32_t>(cap - produced);
            const int rc = isal_inflate(&st_);
            produced = cap - st_.avail_out;
            if (rc != ISAL_DECOMP_OK && rc != ISAL_END_INPUT) {
                err_ = "gzip decompression failed (ISA-L error " + std::to_string(rc) + "): " + path_;
                return -1;
            }
            if (st_.block_state == ISAL_BLOCK_FINISH) {
                // End of one member. Another may follow (bgzip, cat a.gz b.gz).
                if (st_.avail_in == 0) fill();
                if (st_.avail_in >= 2 && st_.next_in[0] == 0x1f && st_.next_in[1] == 0x8b)
                    start_member();
                else
                    eof_ = true;   // trailing bytes that are not gzip: ignored, as gzread does
            }
        }
        return static_cast<long>(produced);
    }

    const std::string& error() const noexcept { return err_; }

    void close() noexcept
    {
        if (f_) { std::fclose(f_); f_ = nullptr; }
    }
};

#endif  // TUNA_USE_ISAL
