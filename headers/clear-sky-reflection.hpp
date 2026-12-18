#pragma once
#include <cstdint>
#include <cstdio>
#include <algorithm>
#include <limits>
#include <stdexcept>
#include <string>
#include "types.hpp"
#include "constants.hpp"
#include "helpers.hpp"
#include "image.hpp"
#include "normalise.hpp"
#include "write.hpp"


namespace RMax {

    // Result of the RMAX self-calibration
    struct RhoMax {
        int value{RMAX_DEFAULT};
        MAGIC_INT ground_tolerance{0};   // Heliosat's sig_ground, see GROUND_TOLERANCE_FRACTION
    };

    // What went into an RMAX estimate, kept for the statistics
    struct RhoMaxEstimate {
        int value{0};
        std::int64_t num_samples{0};
        std::int64_t num_used{0};    // samples between the two percentiles
        MAGIC_EXACT sum{0.0};        // their sum
        MAGIC_INT p_low{0};          // value at RMAX_P_LOW
        MAGIC_INT p_high{0};         // value at RMAX_P_HIGH
    };


    // Whether this slot estimates RMAX from its own samples
    inline bool isRhoMaxSlot(const DateTime& t) {
        return t.hour == RMAX_UTC_HOUR && t.minute == RMAX_UTC_MINUTE;
    }

    // Estimates RMAX from the samples. NOTE: reorders the samples
    // Returns false if there are too few samples
    inline bool estimateRhoMax(SampleBuffer& samples, RhoMaxEstimate& est) {

        std::int64_t n = samples.size();
        MAGIC_INT* v = samples.data();

        // Indices of the two percentiles. pm < pmm < n needs roughly n >= 40
        std::int64_t pm  = static_cast<std::int64_t>(RMAX_P_LOW  * n);
        std::int64_t pmm = static_cast<std::int64_t>(RMAX_P_HIGH * n);
        if (pm >= pmm) return false;

        // Only ranks pm..pmm matter, so partition instead of a full sort.
        // Afterwards v[pm] and v[pmm] hold what a sort would put there, and
        // v[pm..pmm) holds exactly the values ranked pm..pmm-1, in some order
        std::nth_element(v, v + pm, v + n);
        std::nth_element(v + pm + 1, v + pmm, v + n);

        MAGIC_EXACT sum = 0.0;
        for (std::int64_t i = pm; i < pmm; i++) sum += v[i];

        est.num_samples = n;
        est.num_used = pmm - pm;
        est.sum = sum;
        est.p_low = v[pm];
        est.p_high = v[pmm];

        // Mean of the brightest pixels, scaled, then kept close to the low percentile
        int rho_max = static_cast<int>(RMAX_SCALE * sum / est.num_used);
        int lo = static_cast<int>(RMAX_CLAMP_LOW  * est.p_low);
        int hi = static_cast<int>(RMAX_CLAMP_HIGH * est.p_low);
        est.value = std::clamp(rho_max, lo, hi);

        std::printf("RMAX: %lld samples, percentiles %d %d, RMAX = %d\n",
                    static_cast<long long>(n), est.p_low, est.p_high, est.value);

        return true;
    }

    // Reads a stored RMAX. Returns false if no readable value
    inline bool readRhoMax(const std::string& path, int& rho_max) {

        std::FILE* f = std::fopen(path.c_str(), "r");
        if (!f) return false;

        bool ok = std::fscanf(f, "%d", &rho_max) == 1;
        std::fclose(f);
        return ok;
    }

    // Stores RMAX so that the other slots of the day can read it
    inline void writeRhoMax(const std::string& path, int rho_max) {

        std::FILE* f = std::fopen(path.c_str(), "w");
        if (!f) throw std::runtime_error("Cannot write RMAX file: " + path);

        std::fprintf(f, "%d \n", rho_max);
        std::fclose(f);
    }


    // Self-calibration of RMAX, the reflectivity of thick cloud.
    // At the RMAX slot it is estimated from the samples and stored,
    // at all other slots the stored value is read (or RMAX_DEFAULT if there is none)
    // Also logs to the rhostat file
    inline RhoMax calibrateRhoMax(ImageList& images, SampleBuffer& samples, Config& c) {

        if (images.size() < 1) throw std::runtime_error("calibrateRhoMax: no images");
        DateTime& slot = images[images.size() - 1].timestamp;

        RhoMax r;
        RhoMaxEstimate est;
        bool estimated = false;
        bool read_stored = false;

        if (isRhoMaxSlot(slot)) {
            estimated = estimateRhoMax(samples, est);
            if (estimated) {
                r.value = est.value;
                writeRhoMax(c.rhomax_file(), r.value);
            } else {
                std::printf("[WARNING]: RMAX slot but only %lld samples, using stored RMAX\n",
                            static_cast<long long>(samples.size()));
            }
        }

        if (!estimated) {
            read_stored = readRhoMax(c.rhomax_file(), r.value);
            if (read_stored) std::printf("Using stored RMAX %d\n", r.value);
            else {
                r.value = RMAX_DEFAULT;
                std::printf("[WARNING]: No stored RMAX in %s, using %d\n", c.rhomax_file().c_str(), r.value);
            }
        }

        r.ground_tolerance = static_cast<MAGIC_INT>(GROUND_TOLERANCE_FRACTION * r.value);

        // ---- stats file ----
        // TODO: Make this nicer. currently its stupid
        std::FILE* stats = std::fopen(c.rhostat_file().c_str(), "a");
        if (!stats) throw std::runtime_error("Cannot open RMAX stats file: " + c.rhostat_file());

        if (estimated) {
            std::fprintf(stats, "# n= %lld date= %04u-%02u-%02u hour= %u min = %u rhomax %d Rmaxsum %lf Rnum %lld \n",
                        static_cast<long long>(est.num_samples), slot.year, slot.month, slot.day,
                        slot.hour, slot.minute, r.value, est.sum, static_cast<long long>(est.num_used));
            std::fprintf(stats, "# rho(97.5,99.9)= %d  %d \n", est.p_low, est.p_high);
            std::fprintf(stats, "## The noon rho_max is %d \n", r.value);
        } else if (read_stored) {
            std::fprintf(stats, "# YES; Use noon rhomax from %s %d \n", c.rhomax_file().c_str(), r.value);
        } else {
            std::fprintf(stats, "# WARNING Cannot read rhomax file, hence instead of the noon rhomax a constant value of %d is used.\n", r.value);
        }

        std::fprintf(stats, "#  sig_ground =%d \n \n", r.ground_tolerance);
        std::fclose(stats);

        return r;
    }

}

// Result from the reflectivity scheme
struct Reflection {

    Matrix min_reflectivity;          // RMIN on the satellite grid. Empty (0 x 0) if not from the archive
    RMax::RhoMax max_reflectivity;    // RMAX and ground tolerance. RhoMax defaults if not from the archive
    bool from_archive = false;        // whether the CLEARSKY archive scheme made these

};

namespace Rmin {

    // Clear-sky (ground) reflectivity of one pixel from its history
    
    // Iterative clipping: clouds are brighter than the ground, so values
    // above the average + tolerance are dropped as cloud and the average of the rest is taken
    // again, until a pass drops nothing
    
    // values    : this pixel in each image, normalised. 0 means no data and is ignored
    // n         : number of values
    // tolerance : RMax::RhoMax::ground_tolerance (Heliosat's sig_ground)
    // returns   : the clear-sky reflectivity, truncated as in the original. 0 if no data
    
    // NOTE: not identical to the old code. 
    inline MAGIC_INT iterate(const MAGIC_INT* values, int n, MAGIC_INT tolerance) {

        MAGIC_EXACT limit = std::numeric_limits<MAGIC_EXACT>::max();
        MAGIC_EXACT average = 0.0;
        int count = -1;     // values used for average

        while (true) {

            int sum = 0;
            int kept = 0;
            for (int k = 0; k < n; k++) {
                if (values[k] != 0 && values[k] <= limit) {
                    sum += values[k];
                    kept++;
                }
            }

            // No data on any day. Can only happen on the first pass
            // the smallest value is never above the average, so it is never dropped
            if (kept == 0) return 0;

            // Nothing dropped since average was taken
            // then we must be converged
            if (kept == count) break;

            count = kept;
            average = static_cast<MAGIC_EXACT>(sum) / count;
            limit = average + tolerance;
        }

        return static_cast<MAGIC_INT>(average);
    }


    // RMIN and RMAX for the image at timestamp. 
    // if CLEARSKY =! ON, this will return empties
    inline Reflection clearSkyReflectivity(Config& c, DateTime timestamp,
        std::string& channel, std::string& home) {

        Reflection result;
        result.from_archive = envFlag("CLEARSKY_ON");

        if (result.from_archive) {

            // get the right filepaths
            c.rmin_out = envString("RMIN_OUT");
            c.rmin_file_list = envString("RMIN_FILE_LIST");

            printf("rmin out is %s and file list is called %s \n", c.rmin_out.c_str(), c.rmin_file_list.c_str());

            // make imagelist
            ImageList images(c.rmin_file_list.c_str());
            if (images.size() == 0) throw std::runtime_error("No images found for the clearsky scheme!");
            images.sort_newest_first();

            // read the images
            images.load_all(channel, satelliteFromEnv(), home);
            printf("All %d images read\n", images.size());

            // make metadata, we can just take from the image read
            Metadata& geoinfo = images[0].info;
            printf("Metadata has %u lines and %u cols \n", geoinfo.num_lines, geoinfo.num_columns);

            // make output matrix
            result.min_reflectivity = Matrix((int)geoinfo.num_lines, (int)geoinfo.num_columns);
            Matrix& reflectivity = result.min_reflectivity;

            // normalise the images
            SampleBuffer rmax_samples(RMAX_MAX_SAMPLES);
            normaliseImages(images, geoinfo, rmax_samples);

            // calibrate rmax
            // if noon, then we estimate rhomax
            // if not noon, read the stored value
            result.max_reflectivity = RMax::calibrateRhoMax(images, rmax_samples, c);
            const RMax::RhoMax& rho_max = result.max_reflectivity;
            printf("RMAX = %d, ground tolerance = %d \n", rho_max.value, rho_max.ground_tolerance);

            unsigned int discarded = 0; 
            unsigned int kept = 0;
            unsigned int pixels = geoinfo.num_columns * geoinfo.num_lines;
            int n = images.size();

            // pixel2LatLon gives longitude relative to the satellite; this makes it absolute
            // (the reverse of the shift specMAGIC makes before geo2Image)
            const MAGIC_EXACT lon_shift = geoinfo.subsatellite_longitude_deg * RAD_PER_DEG;

            #pragma omp parallel for schedule(static, 4096) reduction(+:kept, discarded)
            for (unsigned int pix = 0; pix < pixels; pix++) {

                // NOW IN THE PIXEL LOOP

                int line = pix / geoinfo.num_columns;
                int col = pix % geoinfo.num_columns;

                // flip the image if it needs to be flipped
                int nav_line, nav_col;
                Satellite::orient(geoinfo, line, col, nav_line, nav_col);

                MAGIC_EXACT lat, lon;

                // leave early if dodgy pixel
                if (!Satellite::pixel2LatLon(geoinfo, nav_line, nav_col, lat, lon)) {
                    reflectivity.data()[pix] = 0; 
                    discarded++;
                    continue;
                }
                lon += lon_shift;

                // an array of THIS PIXEL in every image
                MAGIC_INT history[MAX_IMAGES];
                for (int im = 0; im < n; im++)
                    history[im] = images[im].im.data()[pix];

                // once per pixel, on the whole history
                reflectivity.data()[pix] = Rmin::iterate(history, n, rho_max.ground_tolerance);

                kept++;
                
            }

            // write rmin to file, stamped with the time of the day-of image it is for
            reflectivityToFile(reflectivity, timestamp, c);

            printf("Kept %u pixels and discarded %u (%d %%)\n", kept, discarded, 100*discarded/(kept + discarded));

        } else { 
            printf("Running the RMIN scheme with coarse assumptions...\n");
        }

        return result;

    }

}

