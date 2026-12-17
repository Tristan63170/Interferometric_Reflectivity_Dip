# this file contains the functions written and needed for the beam narrowing study

import numpy as np

def gauss2D(X, Y, wx, wy, x0, y0, alpha0, beta0):
    """Function that build the array of the magnetic field for a 2D Gaussian beam coming from a pinhole.
    The values are normalised to 1.

    Args:
        X (numpy array): 2D grid of the x coordinates
        Y (numpy array): 2D grid of the y coordinates
        wx (float): waist of the beam along the x-axis
        wy (float): waist of the beam along the y-axis
        x0 (float): center of the beam position on the x-axis
        y0 (float): center of the beam position on the y-axis
        alpha0 (float): center of the wave vector projection on the x-axis
        beta0 (float): center of the wave vector projection on the y-axis

    Returns:
        out (numpy array):  2D grid of the field (complex)
    """
    out = np.exp(-(((Y - y0) / wy) ** 2) - ((X - x0) / wx) ** 2) * np.exp(
        1j * (alpha0 * (X - x0) + beta0 * (Y - y0))
    )
    return out


def SO1(n1, f1, n2, SC, OA, Delta):
    """Function that simulate the first optic system of our simulation (lens + spherical diopter) and provides its magnification and geometric parameters.
    Args:
        n1 (float): refractive index of middle 1
        f1 (float): focal length of the lens
        n2 (float): refractive index of middle 2 (after de spherical diopter)
        SC (float): radius of curvature of the spherical diopter
        OA (float): distance between the lens center and the object
        Delta (float): optical interval or distance between the image focus of the lens and the object focus of the spherical diopter

    Returns:
        out (float tuple): determined quantities of the SO such as the lens to diopter and diopter to image and object to image distances; and the SO magnification.
    """
    # use of algebric distances in mm
    # lens
    OF1i = f1  # distance lens to image focus
    OF1o = -f1  # distance lens to object focus
    # spherical diopter
    SF2i = n2 * SC / (n2 - n1)  # distance top of the diopter to image focus
    SF2o = n1 * SC / (n1 - n2)  # distance top of the diopter to object focus
    # total centered optical system
    # focus
    if (Delta==0): # security to avoid a per 0 division, this configuration is automatically rejected
        return 0,0,0,0
    F1oFo = OF1i * OF1o / Delta  # distance lens object focus to total system object focus
    F2iFi = -SF2i * SF2o / Delta  # distance spherical diopter image focus to total system image focus
    # principal points
    HoFo = OF1o * SF2o / Delta  # distance object principal point to object focus (fo)
    HiFi = -SF2i * OF1i / Delta  # distance image principal point to image focus (fi)
    # intermediate quantities
    OFo = OF1o + F1oFo  # distance lens to total object focus
    FoA = OA - OFo  # distance total object focus to object
    if (FoA==0): # security to avoid a per 0 division, this configuration is automatically rejected
        return 0,0,0,0
    FiAi = HoFo * HiFi / FoA  # distance image focus to image (from Newton relation of the system)
    # results
    OS = OF1i + Delta - SF2o  # distance lens to diopter top
    SAi = SF2i + F2iFi + FiAi  # distance diopter top to image
    AAi = -OA + OF1i + Delta - SF2o + SAi  # distance object to image
    G = -HoFo / FoA  # magnification of the system
    return OS, SAi, AAi, G


def SO2(n1, f1, n2, SC, SA, Delta):
    """Function that simulate the second optic system of our simulation (lens + spherical diopter) and provides its magnification and geometric parameters.
    Args:
        n1 (float): refractive index of middle 1 (after the spherical diopter)
        f1 (float): focal length of the lens
        n2 (float): refractive index of middle 2 (before the spherical diopter)
        SC (float): radius of curvature of the spherical diopter
        SA (float): distance between the top of the spherical diopter and the object
        Delta (float): optical interval or distance between the image focus of the spherical diopter and the object focus of the lens

    Returns:
        out (float tuple): determined quantities of the SO such as the diopter to lens and lens to image and object to image distances; and the SO magnification.
    """
    # use of algebric distances in mm
    # lens
    OF2i = f1  # distance lens to image focus
    OF2o = -f1  # distance lens to object focus
    # spherical diopter
    SF1o = n2 * SC / (n2 - n1)  # distance top of the diopter to object focus
    SF1i = n1 * SC / (n1 - n2)  # distance top of the diopter to image focus
    # total centered optical system
    # focus
    if (Delta==0): # security to avoid a per 0 division, this configuration is automatically rejected
        return 0,0,0,0
    F1oFo = SF1i * SF1o / Delta  # distance spherical diopter object focus to total system object focus
    F2iFi = -OF2i * OF2o / Delta  # distance lens image focus to total system image focus
    # principal points
    HoFo = OF2o * SF1o / Delta  # distance object principal point to object focus (fo)
    HiFi = -SF1i * OF2i / Delta  # distance image principal point to image focus (fi)
    # intermediate quantities
    SFo = SF1o + F1oFo  # distance spherical diopter to total object focus
    FoA = SA - SFo  # distance total object focus to object
    if (FoA==0): # security to avoid a per 0 division, this configuration is automatically rejected
        return 0,0,0,0
    FiAi = HoFo * HiFi / FoA  # distance image focus to image (from Newton relation of the system)
    # results
    SO = SF1i + Delta - OF2o  # distance diopter top to lens
    OAi = OF2i + F2iFi + FiAi  # distance lens top to image
    AAi = -SA + SF1i + Delta - OF2o + OAi  # distance object to image
    G = -HoFo / FoA  # magnification of the system
    return SO, OAi, AAi, G

def aberration_phase(A, B, w, n, k0, W_ast=0.0, W_coma=0.0, W_sph=0.0, dz=0.0, mirror=False, w_y=None, beta_c=0.0):
    """Phase factor exp(iW) applied to the angular spectrum to model lens aberrations and defocus.

    Args:
        A, B (numpy arrays): spectral grids (alpha, beta) in nm-1
        w (float): beam waist at reflection along x in nm (sets the spectrum edge a_e = 2/w)
        n (float): refractive index of the medium (glass)
        k0 (float): vacuum wave number in nm-1
        W_ast (float): astigmatism, phase at the spectrum edge (rad)
        W_coma (float): coma along x, phase at the spectrum edge (rad)
        W_sph (float): spherical aberration, phase at the spectrum edge (rad)
        dz (float): defocus in nm, counted in the glass
        mirror (bool): True for the reflected beam frame (alpha -> -alpha)
        w_y (float): waist along y in nm, if different from w (cylindrical prism)
        beta_c (float): centre of the spectrum along beta in nm-1 (tilted beam): the aberrations
                        and the defocus are taken about the axis of the beam

    Returns:
        out (numpy array): complex phase factor, same shape as A
    """
    a_ex = 2 / w
    a_ey = 2 / (w if w_y is None else w_y)
    Bc = B - beta_c
    rx = (-A if mirror else A) / a_ex
    ry = Bc / a_ey
    nk = n * k0
    kz = np.sqrt(nk**2 - A**2 - Bc**2 + 0j) - nk
    W = W_ast * (rx**2 - ry**2) + W_coma * (rx**2 + ry**2) * rx + W_sph * (rx**2 + ry**2)**2 + dz * kz
    return np.exp(1j * W)

def gaussian_waist(w0, wavelength, d1, f, d2, R, n):
    """Gaussian beam (pinhole -> lens -> refracting face) by ABCD propagation,
    in one transverse direction.

    Args:
        w0 (float): waist at the pinhole
        wavelength (float): vacuum wavelength
        d1 (float): pinhole - lens distance
        f (float): focal length of the lens
        d2 (float): lens - face distance
        R (float): radius of curvature of the face (> 0 if convex towards the light),
                   np.inf for a plane face (y direction of a cylindrical prism)
        n (float): refractive index of the glass
        all lengths in the same unit

    Returns:
        out (float tuple): waist in the glass, its distance after the face
                           (in the glass), Rayleigh range in the glass
    """
    def prop(d):
        return np.array([[1, d], [0, 1]])
    lens = np.array([[1, 0], [-1 / f, 1]])
    face = np.array([[1, 0], [(1 - n) / (n * R), 1 / n]])
    M = face @ prop(d2) @ lens @ prop(d1)
    q = 1j * np.pi * w0**2 / wavelength
    q = (M[0, 0] * q + M[0, 1]) / (M[1, 0] * q + M[1, 1])
    zR = q.imag
    return np.sqrt(zR * wavelength / (np.pi * n)), -q.real, zR


def polarization_factors(A, B, inc, n, k0, chi=0.0):
    """Geometric factors for the p/s mixing of each plane wave of the beam.

    The polarizer sets the electric field along x (p for the central plane wave),
    or rotated by chi towards y. For a plane wave with beta != 0 the plane of
    incidence is rotated, so this field has both a p and an s component. After
    reflection, the magnetic field is projected on the axes of the reflected beam:
        H_y (co-polarized, what the code computes) = r_p * c_pp + r_s * c_sp
        H_x (cross-polarized)                      = r_p * c_px + r_s * c_sx
    with r_p the TM coefficient of PyMoosh (magnetic field) and r_s the TE one
    (electric field). Normalized so that c_pp = 1 for the central plane wave.

    Args:
        A, B (numpy arrays): spectral grids (alpha, beta) in nm-1, in the frame of the beam
        inc (float): central incidence angle in degrees
        n (float): refractive index of the prism
        k0 (float): vacuum wave number in nm-1
        chi (float): rotation of the polarizer from the x axis, in rad

    Returns:
        out (tuple of numpy arrays): c_pp, c_sp, c_px, c_sx
    """
    t0 = np.deg2rad(inc)
    nk = n * k0
    # frame of the multilayer: z normal to the gold, plane of incidence (x, z)
    k0_hat = np.array([np.sin(t0), 0.0, -np.cos(t0)])   # central direction (towards the gold)
    xb = np.array([np.cos(t0), 0.0, np.sin(t0)])        # x axis of the incident beam
    yb = np.array([0.0, 1.0, 0.0])                      # y axis (common)
    xr = np.array([np.cos(t0), 0.0, -np.sin(t0)])       # x axis of the reflected beam (mirror image of xb)
    kz = np.sqrt(nk**2 - A**2 - B**2)
    # unit wave vector of each plane wave, components in the multilayer frame
    k = [(kz * k0_hat[i] + A * xb[i] + B * yb[i]) / nk for i in range(3)]
    kr = [k[0], k[1], -k[2]]                             # reflected wave vector
    # s unit vector (normal to the plane of incidence) = z x k / |z x k|
    kt = np.sqrt(k[0]**2 + k[1]**2)
    s = [-k[1] / kt, k[0] / kt, np.zeros_like(kt)]
    # p unit vector of the incident electric field: p = s x k
    p = [s[1]*k[2] - s[2]*k[1], s[2]*k[0] - s[0]*k[2], s[0]*k[1] - s[1]*k[0]]
    # field set by the polarizer (sign chosen so that H_y = +1 for the central wave)
    e = -np.cos(chi) * xb + np.sin(chi) * yb
    e_p = e[0]*p[0] + e[1]*p[1] + e[2]*p[2]
    e_s = e[0]*s[0] + e[1]*s[1] + e[2]*s[2]
    # reflected magnetic field: H_r = r_p e_p s + r_s e_s (kr x s)
    krs = [kr[1]*s[2] - kr[2]*s[1], kr[2]*s[0] - kr[0]*s[2], kr[0]*s[1] - kr[1]*s[0]]
    s_y = s[1]
    s_x = s[0]*xr[0] + s[2]*xr[2]
    krs_y = krs[1]
    krs_x = krs[0]*xr[0] + krs[2]*xr[2]
    return e_p * s_y, e_s * krs_y, e_p * s_x, e_s * krs_x