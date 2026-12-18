#include <stdio.h>
#include <omp.h>
#include <string>
#include <cstdlib>
#include <stdexcept>
#include <fstream>
#include "../headers/types.hpp"
#include "../headers/read.hpp"
#include "../headers/image.hpp"
#include "../headers/helpers.hpp"
#include "../headers/run.hpp"
#include "../headers/normalise.hpp"
#include "../headers/clear-sky-reflection.hpp"


int main(int argc, char* argv[]) {

    // Start the timer
    double start_time = omp_get_wtime();

    int threads;

    // get the thread count from environment
    #pragma omp parallel
    {
        threads = omp_get_num_threads();
    }

    // Safety check
    if (argc != 4) {
        fprintf(stderr,
            "Usage: %s <home-directory> <channel> <timer-flag>\n"
            "Expected exactly 3 input arguments, but received %d.\n"
            "Example: %s /path/to/home ir_105 1\n",
            argv[0], argc - 1, argv[0]);
        return 1;
    }

    // Home directory same as in the driver script
    std::string home = argv[1];
    std::string channel = argv[2];     // the mtg channel
    bool timer = std::stoi(argv[3]) != 0;

    // Get setup from the configuration file
    Config c = loadConfig("magic-config.asc", home);

    // Read in the actual satellite image and its metadata
    Image img;
    img.initfromFile(c.path+c.cloud_list);
    img.readImage(channel, satelliteFromEnv(), home);

    AlbedoFallback albedo_fallback = albedoFallbackFromEnv();

    // Optional input fields on the output grid, one NetCDF file per table
    InputFields::Paths paths;
    paths.aerosol = envString("AEROSOL_FILE");
    paths.ozone = envString("OZONE_FILE");
    paths.water_vapour = envString("WATER_VAPOUR_FILE");
    paths.albedo = envString("ALBEDO_FILE");

    Geography geo = outputGrid(c, img.info.subsatellite_longitude_deg);

    InputFields::Inputs inputs;
    inputs.request.strict = envFlag("STRICT_INPUTS");
    inputs.load(paths, geo);
    inputs.check();

    // RMIN GOES HERE 
    bool rmin_from_archive = envFlag("CLEARSKY_ON");
    if (rmin_from_archive) {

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

        // make metadata: we can just take from the image read
        Metadata& geoinfo = images[0].info;
        printf("Metadata has %u lines and %u cols \n", geoinfo.num_lines, geoinfo.num_columns);

        // make output matrix
        Matrix reflectivity((int)geoinfo.num_lines, (int)geoinfo.num_columns);

        // normalise the images
        SampleBuffer rmax_samples(RMAX_MAX_SAMPLES);
        normaliseImages(images, geoinfo, rmax_samples);

        // calibrate rmax
        // if noon, then we estimate rhomax
        // if not noon, read the stored value
        RMax::RhoMax rho_max = RMax::calibrateRhoMax(images, rmax_samples, c);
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
            for (int im = 0; im < n; im++) {

                history[im] = images[im].im.data()[pix];

                reflectivity.data()[pix] = Rmin::clearSkyReflectivity(history, n, rho_max.ground_tolerance);
                
            }

            kept++;
            
        }

        // write rmin to file, stamped with the time of the day-of image it is for
        reflectivityToFile(reflectivity, img.timestamp, c);

        printf("Kept %u pixels and discarded %u (%d %%)\n", kept, discarded, 100*discarded/(kept + discarded));

    } else { 
        printf("Running the RMIN scheme with coarse assumptions...\n");
    }


    // ------ END RMIN

    MagicTables tables(c, img.info.subsatellite_longitude_deg, img.timestamp.month,
        albedo_fallback == AlbedoFallback::MODIS);
    MagicRun run = runMagic(c, img, geo, tables, albedo_fallback, inputs);

    // Output information to file, recording which input fields were used
    run.radiation.toFile(img.timestamp, geo, c, run.attributes);

    // Stop the timer
    double end_time = omp_get_wtime();

    // Only writeout a time if we ask for it
    if (timer) {

        std::ofstream tdat(home+"time.txt", std::ios_base::app);
        tdat << threads << " " << run.loop_seconds << " " << end_time - start_time << std::endl;
        tdat.close();

    }

    printf("Magic finished! Took %.1f seconds. \n", end_time - start_time);



    return 0;

}



// QUESTIONS

// WHy only 3 images for rhomax?
// This thing of writing out a file and then reading back from it is stupid. 
// The rmin scheme should just return or modify a value. (or two, one also for rhomax?)
