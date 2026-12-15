#pragma once 
#include <cstdint>
#include <stdexcept>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include "helpers.hpp"
#include "types.hpp"
#include "image.hpp"
#include "sun_geometry.hpp"
#include "satellite.hpp"

// A fixed-capacity buffer of values that several OpenMP threads can add to.
// just a plain c array underneath...
struct SampleBuffer {

    public:

        explicit SampleBuffer(std::int64_t capacity) : capacity_(capacity) {
            if (capacity_ <= 0) throw std::runtime_error("SampleBuffer: capacity must be positive");
            data_ = new MAGIC_INT[capacity_];
        }

        ~SampleBuffer() { delete[] data_; }

        // delete copy ctor...
        SampleBuffer(const SampleBuffer&) = delete;
        SampleBuffer& operator=(const SampleBuffer&) = delete;

        // wrapper for an atomic add that catches vallue
        void add(MAGIC_INT value) {
            std::int64_t idx;
            #pragma omp atomic capture
            idx = count_++;
            if (idx < capacity_) data_[idx] = value;
        }

        // getter
        std::int64_t size() const noexcept { return count_ < capacity_ ? count_ : capacity_; }

        MAGIC_INT* data() noexcept { return data_; }
        const MAGIC_INT* data() const noexcept { return data_; }

    private:
        std::int64_t capacity_{0};
        std::int64_t count_{0};
        INT* data_{nullptr};
};




inline bool inRegion(int lin, int col) {
    return lin > RMAX_LIN_MIN && lin < RMAX_LIN_MAX && (lin % 2) == 1 &&
           col > RMAX_COL_MIN && col < RMAX_COL_MAX && (col % 2) == 1;
}


// Normalises all images in place
// Also collects the RMAX samples (normalised values)
inline void normaliseImages(ImageList& images, Metadata& geoinfo, SampleBuffer& samples) {

    int n = images.size();
    if (n < 1) throw std::runtime_error("normalise_images: no images");

    int num_lines = static_cast<int>(geoinfo.num_lines);
    int num_columns = static_cast<int>(geoinfo.num_columns);

    // The list holds the same slot on different days, so the time of day of the
    // LAST image is used for all of them (each with its own equation of time)
    EXACT slot_hours = images[n - 1].timestamp.decimal_hours();
    EXACT hours_per_line = geoinfo.full_disk_scan_min / geoinfo.num_lines / 60.0;
    EXACT lon_shift = geoinfo.subsatellite_longitude_deg * PI / 180.0;

    // Per-image values that do not depend on the pixel
    EXACT declination[MAX_IMAGES];
    bool  feeds_rmax[MAX_IMAGES];
    for (int k = 0; k < n; k++) {
        declination[k] = images[k].info.declination;
        feeds_rmax[k]  = (k < RMAX_NUM_IMAGES) && (images[k].timestamp.hour == RMAX_UTC_HOUR);
    }

    // Each iteration only writes to its own line of every image.
    #pragma omp parallel for schedule(dynamic, 4)
    for (int lin = 0; lin < num_lines; lin++) {

        if (lin % 1000 == 0) std::printf("Normalising line %d of %d\n", lin, num_lines);

        // standin for the flipper function
        // TODO: CHECK. Dont flip it twice elloise!!!
        int rlin = num_lines - 1 - lin;

        // Subsolar longitude of every image at the scan time of this line.
        EXACT lon_sun[MAX_IMAGES];
        EXACT utc_hours = slot_hours + lin * hours_per_line;
        for (int k = 0; k < n; k++)
            
            lon_sun[k] = subsolarLongitude(utc_hours, images[k].info.eq_time_min);

        // Find out where the pixel is in geospace
        for (int col = 0; col < num_columns; col++) {

            EXACT lat, lon;
            if (!geo2Image(lat, lon, geoinfo, col, rlin)) {
                for (int k = 0; k < n; k++)
                    images[k].im(lin, col) = 0;
                continue;
            }
            lon += lon_shift;

            // is this pixel in the rmax chosen region?
            bool in_box = inRegion(lin, col);

            for (int k = 0; k < n; k++) {

                INT& pixel = images[k].im(lin, col);

                EXACT coszen = cosSolarZenith(lat, lon, declination[k], lon_sun[k]);
                EXACT sza = std::acos(coszen);

                // Low sun correction
                if (sza > STRAY_LIGHT_SZA) coszen += STRAY_LIGHT_SLOPE * (sza - STRAY_LIGHT_SZA);

                // Stays 0 if sza is not below the limit 
                EXACT corr = 0.0;
                if (sza < MAX_NORMALISE_SZA) corr = static_cast<int>(pixel / coszen);

                corr = std::min(corr, REFL_MAX);
                corr = std::max(corr, REFL_MIN);
                pixel = static_cast<INT>(corr);

                if (in_box && feeds_rmax[k])
                    samples.add(pixel);
            }
        }
    }
}