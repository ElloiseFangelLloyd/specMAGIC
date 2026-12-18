#pragma once

#include <stdexcept>
#include <string>
#include <array>
#include <cmath>
#include "constants.hpp"
#include "types.hpp"
#include "satellite_info.hpp"
#include "navigation.hpp"

namespace Satellite {

    MAGIC_EXACT calcObsTime(unsigned int line, Metadata info, DateTime time);

    int flipVertical(int line, int height);

    int flipHorizontal(int col, int width);

    void orient(const Metadata& info, int line, int col, int& out_line, int& out_col);

    void geo2Image(MAGIC_EXACT lat_rad, MAGIC_EXACT lon_rad, Metadata& metadata,
        unsigned int& col, unsigned int& line);

    bool pixel2LatLon(const Metadata& g, int line, int col, MAGIC_EXACT& lat, MAGIC_EXACT& lon);


}