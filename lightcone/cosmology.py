import numpy as np
from scipy.interpolate import CubicSpline
import lightcone.constants as cst
from lightcone.utils import myprint
from lightcone.configuration import CosmologyConfig


def com_distance(z, cosmo: CosmologyConfig, zmimic=0.0):
    if z <= 0.0:
        return 0.0
    n = 1000
    redshift_grid = np.linspace(0.0, z, n + 1)
    integrand = cosmo.h * 1e7 / cst.mparsck / hubble(redshift_grid, cosmo)
    integral = 0.5 * (integrand[0] + integrand[-1])
    integral += np.sum(integrand[1:-1])
    distance = integral / n * z * cst.c / hubble(zmimic, cosmo)
    return float(distance) / cst.mparsck  # Convert to Mpc


def com_ds(z, cosmo: CosmologyConfig, zmimic=0.0):
    z = np.asarray(z)
    if z.ndim == 0:
        return com_distance(float(z), cosmo, zmimic)
    else:
        return np.array([com_distance(zi, cosmo, zmimic) for zi in z.flat]).reshape(
            z.shape
        )


def hubble(z, cosmo: CosmologyConfig, no_model: bool = False):
    z = np.asarray(z)
    scalar_input = z.ndim == 0
    model = cosmo.model
    if no_model or model is None:
        a = 1.0 / (z + 1.0)
        expansion = (
            cosmo.omega_m / a**3
            + (1.0 - cosmo.omega_m - cosmo.omega_lambda) / a**2
            + darkenergy(z, cosmo)
        )
        hz = cosmo.h * 1e7 / cst.mparsck * np.sqrt(expansion)
    else:
        h_new = CubicSpline(cosmo.z_table, cosmo.h_table)(z) * cst.c / cst.mparsck
        dh_new = CubicSpline(cosmo.z_table, cosmo.friction_table)(z)
        hz = h_new * dh_new
    return float(hz) if scalar_input else hz


def darkenergy(z, cosmo: CosmologyConfig):
    wpar = cosmo.w_param
    omega_lambda = cosmo.omega_lambda
    z = np.asarray(z)
    a = 1.0 / (1.0 + z)
    # Constant equation-of-state parameter.
    if isinstance(wpar, (int, float, np.number)):
        return omega_lambda / a ** (3.0 * (1.0 + wpar))
    # Tabulated equation of state: row 0 = scale factor,row 1 = w(a).
    wpar = np.asarray(wpar, dtype=float)
    if wpar.ndim != 2 or wpar.shape[0] != 2:
        raise ValueError("w_param table must have two rows: scale factor a and w(a).")
    else:
        n = z.size if z.ndim else 1
        a_flat = a.reshape(-1)
        de = np.zeros(n, dtype=float)
        for j, aj in enumerate(a_flat):
            wint = 0.0
            for i in range(wpar.shape[1] - 1, 0, -1):
                a0, a1 = wpar[0, i - 1], wpar[0, i]
                w0, w1 = wpar[1, i - 1], wpar[1, i]
                if a0 > aj:
                    wint += 0.5 * ((1 + w0) / a0 + (1 + w1) / a1) * (a1 - a0)
                elif a1 > aj:
                    wa = w0 + (w1 - w0) * (aj - a0) / (a1 - a0)
                    wint += 0.5 * ((1 + wa) / aj + (1 + w1) / a1) * (a1 - aj)
            de[j] = omega_lambda * np.exp(-3.0 * wint)
        de = de.reshape(z.shape)
    return float(de) if de.ndim == 0 else de


def z2time(z, cosmo: CosmologyConfig):
    z = np.asarray(z, dtype=float)
    scalar_input = z.ndim == 0
    omega_m = cosmo.omega_m
    omega_l = cosmo.omega_lambda
    time = np.full_like(z, -1.0)
    if omega_m < 1.0 and omega_l == 0.0:
        eta = np.arccosh(2.0 * (1.0 - omega_m) / omega_m / (1.0 + z) + 1.0)
        time = (
            omega_m
            / 2.0
            / (1.0 - omega_m) ** 1.5
            * (np.sinh(eta) - eta)
            / hubble(0.0, cosmo, no_model=True)
        )
    elif abs(omega_m - 1.0) < 1e-3:
        time = 2.0 / 3.0 / (1.0 + z) ** 1.5 / hubble(0.0, cosmo, no_model=True)
    elif abs(omega_m + omega_l - 1.0) < 1e-3:
        time = (
            np.arcsinh(np.sqrt(omega_l / omega_m / (1.0 + z) ** 3))
            / 1.5
            / np.sqrt(omega_l)
            / hubble(0.0, cosmo, no_model=True)
        )
    if np.any(time < 0.0):
        myprint("No z2t implemented for this cosmos:", omega_m, omega_l)
    return time.item() if scalar_input else time
