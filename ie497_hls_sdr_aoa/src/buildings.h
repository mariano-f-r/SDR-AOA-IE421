// buildings.h
//
// Building footprints for the SIL simulation, as collected from OpenStreetMap via the
// Overpass API. Each building is represented by its 2D footprint polygon and, where OSM
// provides it, its height. This is the geometry that rays reflect / diffract against inside
// the simulation scene before reaching the reception sphere.
//
// Coordinate frame: to be used with rays.h, polygons are expressed in the receiver's local
// 2D frame (origin = receiver, +x east, +y true north, meters). A projection from WGS84
// lat/lon into this frame is applied at ingestion (see the Overpass fetch / projection).
#pragma once

#include <cstddef>
#include <string>
#include <vector>

#include "rays.h"

// A building footprint in the receiver's local 2D frame. `polygon` lists the vertices in
// order around the footprint (closed loop convention: the last vertex may equal the first or
// the loop closes implicitly). `height_m` is the building height above ground if OSM reports
// it; 0.0 means unknown (callers then use a default).
struct Building {
    std::vector<Vec2> polygon;   // footprint, receiver-local meters
    double height_m = 0.0;       // building height (0 = unknown)
    std::string id;              // OSM way id, for provenance/debugging
    std::string tags;            // concise tag summary (building=*, height=*) for provenance
};

// Number of buildings.
// Loads building footprints from a serialized file written by scripts/fetch_buildings.py.
// The format is one house-format building per line; see that script for the exact schema.
// Throws std::runtime_error if the file can't be opened or is malformed.
std::vector<Building> load_buildings(const std::string& path);