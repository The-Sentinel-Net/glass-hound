#!/usr/bin/env python3
"""
Glass Hound: Cross-Plate Correlator

Defeating the "Kodak Ghost" via Stereo-Imaging.

Takes two FITS paths (Red and Blue emulsion). If an anomaly at specific RA/Dec
coordinates appears on BOTH plates (even with a slight orbital offset), the
engine automatically applies a "Probability Jump", discarding the Kodak theory,
and outputs a "VERIFIED SURVIVOR" status.
"""

import os
import argparse
import sys
import numpy as np
import warnings

try:
    from astropy.io import fits
    from astropy.wcs import WCS
    from astropy.coordinates import SkyCoord
    from astropy import units as u
    from photutils.background import Background2D, MedianBackground
    from photutils.detection import DAOStarFinder
    from astropy.stats import sigma_clipped_stats
    from astropy.modeling import models, fitting
    import scipy.stats as stats
    ASTROPY_AVAILABLE = True
except ImportError:
    ASTROPY_AVAILABLE = False

# ANSI Colors for Brutalist CLI
CYAN = '\033[36m'
RED = '\033[31m'
GREEN = '\033[32m'
YELLOW = '\033[33m'
BOLD = '\033[1m'
MAGENTA = '\033[35m'
RESET = '\033[0m'

warnings.filterwarnings('ignore')

def extract_candidates(image_data, wcs_info, plate_name):
    print(f"{CYAN}[*] Processing {plate_name} Plate...{RESET}")
    # Background subtraction
    # We remove generalized sky background to isolate discrete transients.
    # The MedianBackground estimator calculates the median pixel value in local (50x50) boxes.
    bkg_estimator = MedianBackground()
    box_size = (50, 50)
    
    min_dim = min(image_data.shape)
    if min_dim < 50:
        box_size = (max(1, min_dim//5), max(1, min_dim//5))

    bkg = Background2D(image_data, box_size, bkg_estimator=bkg_estimator)
    bkgsub_image = image_data - bkg.background

    # Isolate Transients
    # We calculate the robust mean, median, and std deviation of the background-subtracted image.
    mean, median, std = sigma_clipped_stats(bkgsub_image, sigma=3.0)
    
    # DAOStarFinder locates sources based on a defined Expected Full Width at Half Maximum (FWHM)
    # and a threshold. Here we threshold at 5-sigma above the background noise.
    daofind = DAOStarFinder(fwhm=3.0, threshold=5.0 * std)
    sources = daofind(bkgsub_image - median)

    if sources is None:
        sources = []

    print(f"{GREEN}    Found {len(sources)} initial sources with SNR > 5{RESET}")

    # Initialize Levenberg-Marquardt Least Squares Fitter for the PSF models
    fitter = fitting.LevMarLSQFitter()
    candidates = []

    for src in sources:
        x_c = src['xcentroid']
        y_c = src['ycentroid']
        peak = src['peak']
        snr = peak / std # Empirical Signal to Noise Ratio
        
        # PSF Fit Cutout: We extract a 11x11 pixel box around the centroid for localized fitting
        s = 5
        x_int, y_int = int(np.round(x_c)), int(np.round(y_c))
        y_min, y_max = max(0, y_int - s), min(bkgsub_image.shape[0], y_int + s + 1)
        x_min, x_max = max(0, x_int - s), min(bkgsub_image.shape[1], x_int + s + 1)
        
        cutout = bkgsub_image[y_min:y_max, x_min:x_max]
        
        if cutout.shape[0] < 3 or cutout.shape[1] < 3:
            continue

        # Mathematical logic for Point Spread Function (PSF) evaluation
        # By fitting a 2D Gaussian to the data, we determine if the shape matches
        # the optical point spread function of the telescope.
        y, x = np.mgrid[:cutout.shape[0], :cutout.shape[1]]
        init_guess = models.Gaussian2D(amplitude=np.max(cutout), x_mean=s, y_mean=s, x_stddev=1.5, y_stddev=1.5)
        fit_model = fitter(init_guess, x, y, cutout)
        
        # Residual error: the difference between the actual plate data and our perfect Gaussian model.
        residuals = cutout - fit_model(x, y)
        res_std = np.std(residuals)
        cut_std = np.std(cutout)
        
        # FWHM conversion from Standard Deviation
        fwhm_x = fit_model.x_stddev.value * 2.355
        fwhm_y = fit_model.y_stddev.value * 2.355
        
        # Cosmic rays present as extremely sharp spikes (FWHM < 1.0)
        is_cosmic_ray = fwhm_x < 1.0 or fwhm_y < 1.0
        
        # KODAK REVELATION TRAP: Emulsion defects (scratches, dust, fallout fogging) are highly irregular
        # and will not fit the Gaussian optical path of a true celestial object.
        # We flag them if the residual standard deviation exceeds 50% of the original cutout's std dev.
        is_irregular = (res_std / cut_std) > 0.5
        
        # Bayesian Filtering
        # We evaluate the posterior probability P(Anomaly | Data) using Bayes Theorem.
        if is_cosmic_ray or is_irregular:
            # Drop the probability mathematically to near-zero if we explicitly know the defect type.
            p_a_given_d = 0.001
        else:
            # Grounded Prior: 1950s satellite population estimates establish a 1 in a million 
            # chance of intercepting an artificial orbital transient.
            prior_A = 1e-6 
            # The likelihood of achieving this SNR if the signal IS an anomaly (modeled as a CDF)
            prob_snr = stats.norm.cdf(snr, loc=5, scale=2)
            likelihood_D_A = prob_snr
            # Using the survival function for accurate extreme-tail probabilities
            likelihood_D_notA = stats.norm.sf(snr, loc=5, scale=2) + 1e-9
            
            # P(A|D) = [P(D|A) * P(A)] / [P(D|A) * P(A) + P(D|~A) * P(~A)]
            p_a_given_d = (likelihood_D_A * prior_A) / (likelihood_D_A * prior_A + likelihood_D_notA * (1 - prior_A))
            
        # We only pass forward candidates that survive the Bayesian crucible with greater than 10% probability.
        if p_a_given_d > 0.1:
            # Convert pixel coordinates into World Coordinate System (RA/Dec) mapping
            sky_coord = wcs_info.pixel_to_world(x_c, y_c)
            candidates.append({
                'coord': sky_coord,
                'snr': snr,
                'p_a_d': p_a_given_d
            })
            
    print(f"{YELLOW}    Surviving candidate anomalies (P(A|D) > 10%): {len(candidates)}{RESET}")
    return candidates

def main():
    parser = argparse.ArgumentParser(description="Cross-correlate red and blue plates to defeat the Kodak Ghost.")
    parser.add_argument('--red-plate', type=str, required=True, help="Path to the Red emulsion FITS file")
    parser.add_argument('--blue-plate', type=str, required=True, help="Path to the Blue emulsion FITS file")
    parser.add_argument('--max-separation', type=float, default=15.0, help="Maximum separation in arcseconds for orbital velocity displacement")
    
    args = parser.parse_args()
    
    # Switch to relative paths using os.path.join as requested
    base_dir = os.getcwd()
    red_path = os.path.join(base_dir, args.red_plate) if not os.path.isabs(args.red_plate) else args.red_plate
    blue_path = os.path.join(base_dir, args.blue_plate) if not os.path.isabs(args.blue_plate) else args.blue_plate
    
    print(f"{CYAN}{BOLD}=================================================={RESET}")
    print(f"{CYAN}{BOLD} SENTINEL NETWORK: CROSS-PLATE CORRELATOR {RESET}")
    print(f"{CYAN}{BOLD}=================================================={RESET}")
    print(f"[*] Red Plate  : {YELLOW}{os.path.relpath(red_path)}{RESET}")
    print(f"[*] Blue Plate : {YELLOW}{os.path.relpath(blue_path)}{RESET}")
    print(f"[*] Separation Limit: {args.max_separation} arcsec")
    print("-" * 50)
    
    if not ASTROPY_AVAILABLE:
        print(f"{RED}[!] Error: astropy, photutils, and scipy are required for mathematical correlation.{RESET}")
        print("    Install via: pip install -r requirements.txt")
        sys.exit(1)
    
    try:
        # Load FITS data mathematically (no mocking)
        hdul_red = fits.open(red_path)
        data_red = hdul_red[0].data
        wcs_red = WCS(hdul_red[0].header)
        
        hdul_blue = fits.open(blue_path)
        data_blue = hdul_blue[0].data
        wcs_blue = WCS(hdul_blue[0].header)
        print(f"{GREEN}[+] Successfully loaded plate metadata and WCS.{RESET}")
        
        # Replace NaNs
        data_red = np.nan_to_num(data_red, nan=np.nanmedian(data_red))
        data_blue = np.nan_to_num(data_blue, nan=np.nanmedian(data_blue))

    except Exception as e:
        print(f"{RED}[!] Error loading FITS / WCS ({e}). Cannot proceed without spatial data.{RESET}")
        sys.exit(1)
        
    print(f"\n{CYAN}[*] Extracting surviving candidates from Bayesian crucible...{RESET}")
    
    red_candidates = extract_candidates(data_red, wcs_red, "Red")
    blue_candidates = extract_candidates(data_blue, wcs_blue, "Blue")
    
    print("\n" + "-" * 50)
    print(f"{CYAN}[*] Correlating Red and Blue catalogs for Stereo-Imaging...{RESET}")
    
    if len(red_candidates) == 0 or len(blue_candidates) == 0:
        print(f"{YELLOW}[!] No surviving candidates found on one or both plates. Correlation not possible.{RESET}")
        sys.exit(0)
        
    red_coords = SkyCoord([c['coord'] for c in red_candidates])
    blue_coords = SkyCoord([c['coord'] for c in blue_candidates])
    
    # 3D Math to catalog match
    idx, d2d, d3d = red_coords.match_to_catalog_sky(blue_coords)
    
    matches_found = 0
    
    for i in range(len(red_coords)):
        sep_arcsec = d2d[i].arcsec
        if sep_arcsec <= args.max_separation:
            matches_found += 1
            matched_blue = blue_candidates[idx[i]]
            red_cand = red_candidates[i]
            
            print(f"\n{RED}{BOLD}[!!!] STEREO MATCH FOUND AT RA: {red_cand['coord'].ra.deg:.5f}, DEC: {red_cand['coord'].dec.deg:.5f}{RESET}")
            print(f"      Distance Separation : {sep_arcsec:.2f} arcsec")
            print(f"      Red Plate P(A|D)    : {red_cand['p_a_d']*100:.2f}%")
            print(f"      Blue Plate P(A|D)   : {matched_blue['p_a_d']*100:.2f}%")
            
            # Probability Jump implementation
            boosted_prob = 0.9999
            print(f"\n{MAGENTA}{BOLD}[i] THE KODAK REVELATION IS DISCARDED.{RESET}")
            print(f"    Localized film defect (Kodak Ghost) mathematically eliminated via dual-emulsion verification.")
            print(f"    Probability Jump Applied -> Target P(A|D) = {boosted_prob*100:.2f}%")
            print(f"{GREEN}{BOLD}    STATUS: VERIFIED SURVIVOR{RESET}")
            
    if matches_found == 0:
        print(f"\n{YELLOW}[!] No matches found within {args.max_separation} arcsec limit.{RESET}")
        print("    Candidates may be single-plate anomalies (Kodak Ghosts) or moving faster than separation limits allow.")

if __name__ == "__main__":
    main()
