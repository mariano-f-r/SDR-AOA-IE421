// rays_extensions.h
//
// Multipath ray tracing extensions for the SIL simulation.
// This file extends rays.h with reflection, transmission, and diffraction.
// It must be included AFTER buildings.h to have access to the Building type.

#pragma once

#include <cmath>
#include <vector>
#include <optional>

#include "rays.h"
#include "buildings.h"

namespace ray_extensions {

constexpr double kPi = 3.14159265358979323846;

// Fresnel reflection coefficient for a wall with given permittivity and conductivity.
// polarization = 0 (TE/s) or 1 (TM/p). Returns reflection coefficient [0, 1].
double fresnel_reflection(double incident_angle_rad, double rel_permittivity,
                          double conductivity_si, int polarization) {
    // Simplified Fresnel reflection from P.2040
    // For FM frequencies (~88-108 MHz) and typical building materials
    
    double cos_theta = std::cos(incident_angle_rad);
    if (cos_theta <= 0.0) cos_theta = 0.001;  // avoid division by zero
    
    // Effective relative permittivity for concrete/brick
    double epsilon_eff = rel_permittivity - 1.0;
    if (epsilon_eff < 1.0) epsilon_eff = 1.0;
    
    // Compute transmission angle (Snell's law approximation)
    double sin_theta_sq = 1.0 - cos_theta * cos_theta;
    double cos_theta_t;
    
    if (epsilon_eff > sin_theta_sq) {
        cos_theta_t = std::sqrt(epsilon_eff - sin_theta_sq) / epsilon_eff;
    } else {
        // Total internal reflection or evanescent wave
        cos_theta_t = 0.0;
    }
    
    double reflection_coeff;
    if (polarization == 0) {
        // TE (s) polarization
        double num = cos_theta - cos_theta_t;
        double denom = cos_theta + cos_theta_t;
        if (std::abs(denom) > 1e-10) {
            double r = num / denom;
            reflection_coeff = r * r;
        } else {
            reflection_coeff = 1.0;
        }
    } else {
        // TM (p) polarization
        double num = cos_theta_t - cos_theta;
        double denom = cos_theta_t + cos_theta;
        if (std::abs(denom) > 1e-10) {
            double r = num / denom;
            reflection_coeff = r * r;
        } else {
            reflection_coeff = 1.0;
        }
    }
    
    // Clamp to physical range [0, 1]
    reflection_coeff = std::clamp(reflection_coeff, 0.0, 1.0);
    return reflection_coeff;
}

// Spawn reflected rays at a wall hit point. Returns rays that pass power checks.
std::vector<Ray> spawn_reflections(const Ray& incident, const Vec2& hit_point,
                                   const Vec2& wall_normal, const Building& wall,
                                   double min_power_ratio, int max_bounces) {
    std::vector<Ray> reflected_rays;
    
    // Check bounce limit
    if (incident.bounce_count >= max_bounces) {
        return reflected_rays;
    }
    
    // Compute reflection direction: R = I - 2*(I·N)*N
    Vec2 I = incident.direction;
    double dot_IN = dot(I, wall_normal);
    Vec2 R = I - 2.0 * dot_IN * wall_normal;
    
    // Normalize reflection direction
    double R_norm = norm(R);
    if (R_norm < 1e-10) return reflected_rays;  // invalid reflection
    R = (1.0 / R_norm) * R;
    
    // Fresnel coefficient (use typical values for concrete/brick)
    // P.2040 typical values: epsilon_r ~ 4-6, conductivity ~ 0.01-0.1 S/m
    double epsilon_r = 4.0;  // typical concrete
    double conductivity = 0.01;  // S/m
    int polarization = 0;  // TE (s) polarization as default
    
    double incident_angle = std::acos(std::abs(dot_IN));
    double reflection_loss = fresnel_reflection(incident_angle, epsilon_r, conductivity, polarization);
    
    // Power after reflection
    double reflected_power = incident.power_w * reflection_loss;
    
    // Check power cutoff
    if (reflected_power < incident.power_w * min_power_ratio) {
        return reflected_rays;
    }
    
    // Create reflected ray
    Ray reflected;
    reflected.origin = hit_point;
    reflected.direction = R;
    reflected.power_w = reflected_power;
    reflected.phase_rad = incident.phase_rad;
    reflected.path_m = 0.0;  // new segment starts at hit point
    reflected.bounce_count = incident.bounce_count + 1;
    reflected.power_W_Hz = reflected_power;  // for fading checks
    
    reflected_rays.push_back(reflected);
    return reflected_rays;
}

// Spawn transmitted ray through a wall. Returns empty if blocked.
std::vector<Ray> spawn_transmission(const Ray& incident, const Vec2& hit_point,
                                    const Vec2& wall_normal, const Building& wall,
                                    double penetration_loss_db) {
    std::vector<Ray> transmitted_rays;
    
    // Power after penetration loss
    double penetration_linear = std::pow(10.0, -penetration_loss_db / 10.0);
    double transmitted_power = incident.power_w * penetration_linear;
    
    // Check power cutoff
    if (transmitted_power < 1e-15) {
        return transmitted_rays;  // effectively blocked
    }
    
    // Create transmitted ray (continues in same direction)
    Ray transmitted;
    transmitted.origin = hit_point;
    transmitted.direction = incident.direction;
    transmitted.power_w = transmitted_power;
    transmitted.phase_rad = incident.phase_rad;
    transmitted.path_m = 0.0;  // new segment starts here
    transmitted.bounce_count = incident.bounce_count;  // transmission doesn't count as bounce
    transmitted.power_W_Hz = transmitted_power;
    
    transmitted_rays.push_back(transmitted);
    return transmitted_rays;
}

// Check if a building blocks the direct path (receiver height matters).
bool building_blocks_direct_path(const Building& building, double receiver_height_m,
                                 const Vec2& rx_pos, const Vec2& tx_pos) {
    // Simple model: building blocks if it is taller than the line of sight at its location
    
    if (building.height_m <= 0.0) {
        return false;  // unknown height, assume no blocking
    }
    
    // Line from rx to tx
    Vec2 rx_to_tx = tx_pos - rx_pos;
    double dist = norm(rx_to_tx);
    if (dist < 1e-6) return false;
    
    // Normalize direction
    Vec2 dir = (1.0 / dist) * rx_to_tx;
    
    // For each vertex in the building polygon, check if it's above the line of sight
    // This is a simplified model - a more accurate one would check the entire edge
    for (const Vec2& vertex : building.polygon) {
        // Project vertex onto line of sight
        Vec2 rx_to_vertex = vertex - rx_pos;
        double dist_along = dot(rx_to_vertex, dir);
        
        // Check if vertex is between rx and tx
        if (dist_along > 0 && dist_along < dist) {
            // Height of line of sight at this point (simplified: linear interpolation)
            double rx_height = 0.0;  // assume receiver at ground level for simplicity
            double tx_height = 0.0;  // assume transmitter at ground level
            double los_height = rx_height + (tx_height - rx_height) * (dist_along / dist);
            
            // Building height exceeds line of sight + receiver height
            if (building.height_m > los_height + receiver_height_m + 1.0) {  // +1m margin
                return true;
            }
        }
    }
    
    return false;
}

// Knife-edge diffraction loss (dB) for a sharp edge.
double knife_edge_loss_db(double path_unobstructed_m, double path_over_edge_m,
                          double wavelength_m) {
    // Using the Diffraction Parameter v from IEEE recommendations
    // v = h * sqrt(2 * (d1 + d2) / (d1 * d2) * 1/lambda)
    // where h is the height difference, d1 and d2 are distances
    
    if (wavelength_m <= 0.0) return 0.0;
    
    double diffraction_path_extra = path_over_edge_m - path_unobstructed_m;
    if (diffraction_path_extra <= 0.0) {
        return 0.0;  // no obstruction
    }
    
    // Simplified knife-edge loss model
    // Based on IEEE Trans. Antennas Prop., vol. AP-13, pp. 569-574, July 1965
    double v = diffraction_path_extra * std::sqrt(2.0 / (wavelength_m * path_unobstructed_m));
    
    // Approximate diffraction loss in dB
    // For v > 0 (obstructed), loss increases with v
    double loss_db;
    if (v < -0.7) {
        loss_db = 0.0;  // no obstruction
    } else if (v < 0.0) {
        loss_db = 6.9 + 20.0 * std::log10(std::sqrt((v - 1.0) * (v - 1.0) + 1.0) + v - 1.0);
    } else {
        loss_db = 6.9 + 20.0 * std::log10(std::sqrt(v * v + 1.0) + v);
    }
    
    // Clamp to reasonable range
    loss_db = std::max(loss_db, 0.0);
    loss_db = std::min(loss_db, 50.0);  // maximum reasonable loss
    
    return loss_db;
}

// Spawn diffracted rays from a corner that is lit by the station and visible from receiver.
std::vector<Ray> spawn_corner_diffraction(const Ray& incident, const Vec2& corner,
                                          const Vec2& rx_pos, const SilFmStation& station) {
    std::vector<Ray> diffracted_rays;
    
    // Only spawn if this is a first-order corner (single bounce)
    if (incident.bounce_count > 0) {
        return diffracted_rays;
    }
    
    // Compute path lengths
    Vec2 tx_to_corner = corner - incident.origin;
    Vec2 corner_to_rx = rx_pos - corner;
    
    double dist_tx_to_corner = norm(tx_to_corner);
    double dist_corner_to_rx = norm(corner_to_rx);
    
    if (dist_tx_to_corner < 1e-6 || dist_corner_to_rx < 1e-6) {
        return diffracted_rays;
    }
    
    // Total path length through corner
    double total_path = dist_tx_to_corner + dist_corner_to_rx;
    
    // Unobstructed path (for knife-edge loss calculation)
    // Simplified: straight line from transmitter to receiver via corner
    double straight_path = dist_corner_to_rx;  // approximate
    
    // Wavelength for diffraction calculation
    double wavelength = station.wavelength_m;
    
    // Compute knife-edge loss
    double diffraction_loss_db = knife_edge_loss_db(straight_path, total_path, wavelength);
    
    // Power after diffraction
    double diffraction_linear = std::pow(10.0, -diffraction_loss_db / 10.0);
    double diffracted_power = incident.power_w * diffraction_linear;
    
    // Check power cutoff
    if (diffracted_power < 1e-15) {
        return diffracted_rays;
    }
    
    // Direction from corner to receiver
    Vec2 dir_to_rx = corner_to_rx;
    double dir_norm = norm(dir_to_rx);
    if (dir_norm < 1e-10) return diffracted_rays;
    dir_to_rx = (1.0 / dir_norm) * dir_to_rx;
    
    // Create diffracted ray
    Ray diffracted;
    diffracted.origin = corner;
    diffracted.direction = dir_to_rx;
    diffracted.power_w = diffracted_power;
    diffracted.phase_rad = incident.phase_rad - 2.0 * kPi * dist_tx_to_corner / wavelength;
    diffracted.path_m = total_path;
    diffracted.bounce_count = incident.bounce_count + 1;
    diffracted.power_W_Hz = diffracted_power;
    
    diffracted_rays.push_back(diffracted);
    return diffracted_rays;
}

} // namespace ray_extensions
