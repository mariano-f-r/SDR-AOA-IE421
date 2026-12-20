// buildings.cpp
#include "buildings.h"

#include <cstdlib>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace {

// Parse "x1,y1,x2,y2,...,xN,yN" into an ordered footprint polygon.
std::vector<Vec2> parse_polygon(const std::string& field) {
    std::vector<Vec2> pts;
    std::stringstream ss(field);
    std::string token;
    while (std::getline(ss, token, ',')) {
        Vec2 p;
        std::stringstream num(token);
        num >> p.x;
        if (!num) throw std::runtime_error("building polygon: bad x coordinate '" + token + "'");
        if (!std::getline(ss, token, ',')) throw std::runtime_error("building polygon: missing y");
        std::stringstream numy(token);
        numy >> p.y;
        if (!numy) throw std::runtime_error("building polygon: bad y coordinate '" + token + "'");
        pts.push_back(p);
    }
    return pts;
}

}  // namespace

std::vector<Building> load_buildings(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open buildings file: " + path);

    std::vector<Building> buildings;
    std::string line;
    std::size_t line_no = 0;
    while (std::getline(in, line)) {
        ++line_no;
        if (line.empty() || line[0] == '#') continue;  // skip blanks and comments

        // Schema (written by scripts/fetch_buildings.py):
        //   <id> | <height_m> | x0,y0,x1,y1,...,xN,yN | <tags...>
        std::size_t pa = line.find('|');
        std::size_t pb = pa == std::string::npos ? std::string::npos : line.find('|', pa + 1);
        std::size_t pc = pb == std::string::npos ? std::string::npos : line.find('|', pb + 1);
        if (pa == std::string::npos || pb == std::string::npos || pc == std::string::npos) {
            throw std::runtime_error("buildings file line " + std::to_string(line_no) +
                                     ": expected '<id> | <height> | <poly> | <tags>'");
        }

        Building b;
        b.id = line.substr(0, pa);
        b.height_m = std::strtod(line.substr(pa + 1, pb - pa - 1).c_str(), nullptr);
        b.polygon = parse_polygon(line.substr(pb + 1, pc - pb - 1));
        b.tags = line.substr(pc + 1);
        if (b.polygon.size() < 3) {
            throw std::runtime_error("buildings file line " + std::to_string(line_no) +
                                     ": polygon needs at least 3 vertices");
        }
        buildings.push_back(std::move(b));
    }
    return buildings;
}