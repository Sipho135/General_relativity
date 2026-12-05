"""Leading circular quadrupole inspiral in geometric units G=c=1."""
from dataclasses import dataclass
import math
import numpy as np


@dataclass
class Inspiral:
    time: np.ndarray
    separation: np.ndarray
    phase: np.ndarray
    frequency: np.ndarray
    strain: np.ndarray
    strain_rate: np.ndarray
    strain_acceleration: np.ndarray
    parameters: dict


def quadrupole_inspiral(*, m1=0.5, m2=0.5, start=12.0, stop=10.0,
                       distance=10000.0, inclination=0.0, phase0=0.0,
                       samples_per_cycle=256):
    """Leading Newtonian energy balance; deliberately stop before merger.

    start/stop/distance are lengths, masses are geometric lengths, and
    inclination is the angle to orbital angular momentum in radians.
    Time is retarded observer time relative to the first sample (no redshift).
    """
    if not all(np.isfinite(v) for v in (m1, m2, start, stop, distance, inclination, phase0)):
        raise ValueError("All source parameters must be finite.")
    if m1 <= 0 or m2 <= 0 or distance <= 0 or not start > stop:
        raise ValueError("Require positive masses/distance and start > stop.")
    mass = m1+m2
    if stop < 10*mass:
        raise ValueError("This weak-field toy model requires stop >= 10*(m1+m2).")
    if not 0 <= inclination <= np.pi:
        raise ValueError("Inclination must be in [0, pi].")
    if not isinstance(samples_per_cycle, int) or samples_per_cycle < 32:
        raise ValueError("Use at least 32 samples per shortest wave cycle.")
    f_start = np.sqrt(mass/start**3)/np.pi
    if distance*f_start < 10:
        raise ValueError("Place the ring at least 10 initial wavelengths from the binary.")
    reduced_mass = m1*m2/mass
    a = 64*reduced_mass*mass**2/5
    duration = (start**4-stop**4)/(4*a)
    f_stop = np.sqrt(mass/stop**3)/np.pi
    steps = max(2, math.ceil(duration*f_stop*samples_per_cycle))
    time = np.linspace(0, duration, steps+1)
    radius = (start**4-4*a*time)**0.25
    radius[-1] = stop
    phase = phase0 + 4*np.sqrt(mass)/(5*a)*(start**2.5-radius**2.5)
    omega = 2*np.sqrt(mass/radius**3)
    radius_rate = -a/radius**3
    omega_rate = -1.5*omega*radius_rate/radius
    amplitude = 4*reduced_mass*mass/(distance*radius)
    amplitude_rate = -amplitude*radius_rate/radius
    amplitude_acceleration = 5*amplitude*a*a/radius**8
    cosine, sine = np.cos(phase), np.sin(phase)
    c = np.cos(inclination)
    plus_factor = (1+c*c)/2
    strain = np.column_stack((plus_factor*amplitude*cosine, c*amplitude*sine))
    rate = np.column_stack((plus_factor*(amplitude_rate*cosine-amplitude*omega*sine),
                            c*(amplitude_rate*sine+amplitude*omega*cosine)))
    term1 = amplitude_acceleration-amplitude*omega**2
    term2 = 2*amplitude_rate*omega+amplitude*omega_rate
    acceleration = np.column_stack((plus_factor*(term1*cosine-term2*sine),
                                    c*(term1*sine+term2*cosine)))
    parameters = dict(m1=m1, m2=m2, start=start, stop=stop, distance=distance,
                      inclination=inclination, phase0=phase0,
                      samples_per_cycle=samples_per_cycle)
    return Inspiral(time, radius, phase, omega/(2*np.pi), strain, rate, acceleration, parameters)
