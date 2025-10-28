from helper_conversions import cm_per_s_TO_m_per_day
from constants import (
    CONFIG,
    DEFAULT_PARTICLE_DENSITY,
    FRACTAL_DIMENSION_AGGREGATE, 
    FRACTAL_DIMENSTION_SMALL_PARTICLE,
    GRAVITY, 
    mu, 
    PARTICLE_GEOMETRY, 
    SEAWATER_DENISTY
)
from calculations import calculate_cutoff_FIXME, calculate_rs_3_minus_d_FIXME

def calculate_density_based_sinking_rate(particle_radius, rs_3_minus_d):
    fixme = particle_radius/100
    density_diff = DEFAULT_PARTICLE_DENSITY-SEAWATER_DENISTY
    ## FIXME BREAK UP
    w_aggregate=GRAVITY*PARTICLE_GEOMETRY*density_diff*1000*fixme**(FRACTAL_DIMENSION_AGGREGATE-1)*rs_3_minus_d/(18*mu)*100 # cm/s, Omand 2020, POM Note4 Trang, Sinking rate based on density at certain depth and based on the change of fluid density at depth
    return cm_per_s_TO_m_per_day(w_aggregate)
                                                      

def calculate_sinking_rate_for_solid_particle(particle_radius, particle_density=None, fluid_density=SEAWATER_DENISTY):
    if not particle_density:
        particle_density = CONFIG["particle_density"]
    fixme = particle_radius/100 # convert particle radius to meters?
    density_diff = particle_density-fluid_density
    ## FIXME BREAK UP
    w_smallpa_in_meters =GRAVITY*PARTICLE_GEOMETRY*density_diff*1000*fixme**(FRACTAL_DIMENSTION_SMALL_PARTICLE-1)/(18*mu) # m/s
    w_smallpa = w_smallpa_in_meters*100 #c convet to m/s, Sinking rate for solid particle fraction dimension D=3 aka a_s^(D-3)=1
    return cm_per_s_TO_m_per_day(w_smallpa)

def calculate_particle_sinking_rate(particle_radius): 
    """
    particle_radius: cm
    Output as m/day
    small particles are calculated as solid/with default particle density, larger aggregates are calculated based on rs_3_minus_d ??
    """
    rs_3_minus_d = calculate_rs_3_minus_d_FIXME(mu=mu, Af=PARTICLE_GEOMETRY, c_avg_pa_ref=DEFAULT_PARTICLE_DENSITY, fluid_density=SEAWATER_DENISTY, fractal_dimension=FRACTAL_DIMENSION_AGGREGATE)
    cutoff = calculate_cutoff_FIXME(rs_3_minus_d, FRACTAL_DIMENSION_AGGREGATE)
    if particle_radius <= cutoff:
        return calculate_sinking_rate_for_solid_particle(particle_radius)
    else:
        return calculate_density_based_sinking_rate(particle_radius, rs_3_minus_d)
  