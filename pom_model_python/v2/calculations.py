import numpy as np
DEFAULT_PHYCHOSPEHERE_RADIUS = 10E-3 # cm



def calculate_phychosphere_size_treatment_cutoff(particle_radius, phychospehere_radius):
    return 4/3*np.pi((particle_radius - phychospehere_radius)**3 - particle_radius**3) 

def stokes_law(particle_radius, particle_velocity, dynamic_viscosity):
    """
    particle_radius             | m
    particle_velocity           | m/s
    dynamic_viscosity           | kg m^-1 s^-1
    returns F (drag force)      | N
    """

    return 6 * np.pi * dynamic_viscosity * particle_radius * particle_velocity


def calculate_particle_sinking_speed():
    """
    dynamic_viscosity                               | kg m^-1 s^-1
    fluid_denisty                                   | kg/m
    
    return w (sinking speed of particle)            | m/s
    """

    pass


## only used in sensitivity analysis?
# TODO where did 4.23 and 1.17 come from?
def caluclate_particle_sinking_rate(particle_radius):
    return 4.23 * particle_radius**1.17



def calculate_density_dependent_detachment_rate():
    pass

def calculate_particle_carrying_capacity_concentration():
    pass

 