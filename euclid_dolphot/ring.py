"""Ring-excess galaxy-light veto (the ``on_galaxy`` flag).

A DOLPHOT "star" that sits on extended light (compact galaxy core, knot in a galaxy, shredded disk) has more light in a
ring around it than the PSF wings predict. Measured on the MER VIS background-subtracted mosaic (0.1" pixels), on
23 x 23 pixel stamps centred on the star:

  core_flux = sum of pixels with r <= 2.5 px
  ring_med  = median of the 8 sector medians (45 deg sectors) of pixels with 4 <= r <= 10 px (0.4-1.0")
  sig_ring  = 1.2533 * sigma_pix / sqrt(N_ring)   (error of a median; sigma_pix = robust MAD sigma of the cutout)
  ring_excess = (ring_med - fpsf * core_flux) / sig_ring
  on_galaxy   = ring_excess > VETO_TH (= 5)

fpsf = ring/core fraction of the PSF, fitted ONCE per catalogue as the median ring_med/core_flux of bright MER point
sources (MER point_like_prob > 0.9, 19.5 < I < 23). It is not transferable between fields or noise levels: refit it
for every catalogue. Sector medians make the measurement insensitive to a single neighbour in the ring.
Computed only for ``star_paper`` rows with I < 90.
"""
import numpy as np

VETO_TH = 5.0
YY, XX = np.mgrid[-11:12, -11:12]
RR = np.hypot(XX, YY)
RING = (RR >= 4) & (RR <= 10)
CORE = RR <= 2.5
SECTOR = np.floor((np.arctan2(YY, XX) + np.pi) / (np.pi / 4)).astype(int) % 8
SECS = [RING & (SECTOR == k) for k in range(8)]
HALF = 11   # stamp half size [px]

# fpsf fit selection
FPSF_PLP_MIN = 0.9
FPSF_MAG = (19.5, 23.0)


def robust_sigma(img, good):
    """1.4826 * MAD of the valid pixels."""
    return 1.4826 * np.median(np.abs(img[good] - np.median(img[good])))


def ring_core(img, x, y):
    """(ring_med, core_flux) arrays for pixel positions x, y (rounded) on img; NaN where the stamp is not fully on the
    image or contains non-finite pixels."""
    ringmed = np.full(len(x), np.nan)
    coref = np.full(len(x), np.nan)
    for i, (x0, y0) in enumerate(zip(np.round(x).astype(int), np.round(y).astype(int))):
        if HALF <= x0 < img.shape[1] - HALF and HALF <= y0 < img.shape[0] - HALF:
            st = img[y0 - HALF:y0 + HALF + 1, x0 - HALF:x0 + HALF + 1]
            if np.isfinite(st).all():
                ringmed[i] = np.median([np.median(st[s]) for s in SECS])
                coref[i] = st[CORE].sum()
    return ringmed, coref


def sig_ring(noise):
    return noise * 1.2533 / np.sqrt(RING.sum())


def fit_fpsf(cat):
    """Field-wide PSF ring/core fraction from bright MER point sources. Returns (fpsf, n_used)."""
    ref = ((cat.mer_point_like_prob > FPSF_PLP_MIN) & (cat.mag_I > FPSF_MAG[0]) & (cat.mag_I < FPSF_MAG[1])
           & np.isfinite(cat.ring_med) & (cat.core_flux > 0))
    return float(np.median(cat.ring_med[ref] / cat.core_flux[ref])), int(ref.sum())


def apply_veto(cat):
    """Add ring_excess and on_galaxy to the merged catalogue (in place). Returns fpsf."""
    fpsf, n = fit_fpsf(cat)
    cat["ring_excess"] = (cat.ring_med - fpsf * cat.core_flux) / cat.sig_ring
    cat["on_galaxy"] = np.nan_to_num(cat.ring_excess.values, nan=-np.inf) > VETO_TH
    print(f"PSF ring/core fraction {fpsf:.3e} from {n} MER point sources")
    return fpsf
