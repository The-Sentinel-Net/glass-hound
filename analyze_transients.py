import sys
import os
import argparse
import numpy as np
import warnings
from astropy.io import fits
from astropy.wcs import WCS
from reproject import reproject_interp
from photutils.background import Background2D, MedianBackground
from photutils.detection import DAOStarFinder
from astropy.stats import sigma_clipped_stats
from astropy.modeling import models, fitting
import scipy.stats as stats
import matplotlib.pyplot as plt
from astropy.visualization import ImageNormalize, LogStretch, ZScaleInterval
from astropy.coordinates import SkyCoord
from astropy import units as u
from astroquery.skyview import SkyView

# --- ANSI Colors for Brutalist CLI ---
CYAN = '\033[36m'
RED = '\033[31m'
GREEN = '\033[32m'
YELLOW = '\033[33m'
BOLD = '\033[1m'
RESET = '\033[0m'

warnings.filterwarnings('ignore')

def print_header():
    print(f"{CYAN}{BOLD}//===================================================================={RESET}")
    print(f"{CYAN}{BOLD}// SENTINEL NETWORK // PROJECT GLASS-HOUND: BAYESIAN ANALYSIS{RESET}")
    print(f"{CYAN}{BOLD}//===================================================================={RESET}\n")

def generate_tactical_png(fits_filepath, output_filename):
    """
    Converts raw FITS data into a styled, high-contrast PNG for the Sentinel Network.
    """
    # 1. Ingest the raw pixel array
    try:
        data = fits.getdata(fits_filepath, ext=0)
    except Exception as e:
        print(f"{RED}[!] ERROR: Failed to read FITS data. {e}{RESET}")
        return

    # 2. Normalize the data (ZScale isolates the signal; LogStretch makes it visible)
    norm = ImageNormalize(data, interval=ZScaleInterval(), stretch=LogStretch())

    # 3. Setup the visual canvas (using a dark hex code for the Sentinel brand)
    fig, ax = plt.subplots(figsize=(8, 8), facecolor='#0a1118')
    ax.set_facecolor('#0a1118')

    # 4. Render the array. 'magma' or 'afmhot' gives it that thermal/radar aesthetic
    im = ax.imshow(data, cmap='magma', norm=norm, origin='lower')

    # 5. Strip the standard matplotlib axes for a cleaner UI look
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_edgecolor('#1e3a5f') # Subtle blue border
        spine.set_linewidth(2)

    # 6. Optional: Add a targeting crosshair at the center (assuming anomaly is centered)
    y_center, x_center = data.shape[0] // 2, data.shape[1] // 2
    ax.axhline(y_center, color='cyan', alpha=0.5, linestyle='--', linewidth=1)
    ax.axvline(x_center, color='cyan', alpha=0.5, linestyle='--', linewidth=1)

    # 7. Output the file
    plt.savefig(output_filename, dpi=300, bbox_inches='tight', facecolor=fig.get_facecolor())
    print(f"{CYAN}[SUCCESS] Tactical PNG exported to {output_filename}{RESET}")
    plt.close()

def fetch_mast_data(file_1950, file_modern):
    print(f"{CYAN}[+] Initiating classified MAST archive telemetry retrieval...{RESET}")
    # Target Center Parameters mapped from XE325
    ra_deg = 212.9291
    dec_deg = 26.8311
    radius_arcmin = 15.0

    target_coord = SkyCoord(ra=ra_deg*u.degree, dec=dec_deg*u.degree, frame='icrs')
    radius = radius_arcmin * u.arcmin
    surveys = ['DSS1 Red', 'DSS2 Red']
    
    try:
        images = SkyView.get_images(
            position=target_coord,
            survey=surveys,
            radius=radius,
            cache=False # Force fresh download
        )
        
        if len(images) != 2:
            print(f"{RED}[!] ERROR: Expected 2 images from MAST, retrieved {len(images)}.{RESET}")
            sys.exit(1)
            
        poss1_hdu = images[0][0]
        poss2_hdu = images[1][0]
        
        # Ensure data directory exists
        os.makedirs(os.path.dirname(file_1950), exist_ok=True)
        
        poss1_hdu.writeto(file_1950, overwrite=True)
        poss2_hdu.writeto(file_modern, overwrite=True)
        print(f"{GREEN}[SUCCESS] Telemetry secured to {file_1950} and {file_modern}{RESET}")
        
    except Exception as e:
        print(f"{RED}[!] Data retrieval failed: {e}{RESET}")
        sys.exit(1)

def main():
    parser = argparse.ArgumentParser(description="GLASS-HOUND Bayesian Anomaly Detector")
    parser.add_argument('--force-download', action='store_true', help="Force download telemetry from the MAST archive")
    args = parser.parse_args()

    print_header()
    
    file_1950 = os.path.join('data', 'XE325_POSS1_1950_transients.fits')
    file_modern = os.path.join('data', 'Control_POSS2_modern.fits')

    # Hybrid "Trust but Verify" Model
    if args.force_download or not (os.path.exists(file_1950) and os.path.exists(file_modern)):
        print(f"{YELLOW}[!] Local telemetry absent or --force-download specified.{RESET}")
        fetch_mast_data(file_1950, file_modern)
    else:
        print(f"{CYAN}[+] Local telemetry verified. Trusting data/ directory...{RESET}")

    try:
        hdul_1950 = fits.open(file_1950)
        data_1950 = hdul_1950[0].data
        header_1950 = hdul_1950[0].header
        wcs_1950 = WCS(header_1950)
        
        hdul_modern = fits.open(file_modern)
        data_modern = hdul_modern[0].data
        header_modern = hdul_modern[0].header
        wcs_modern = WCS(header_modern)
    except Exception as e:
        print(f"{RED}[!] Error loading fits files: {e}{RESET}")
        return

    print(f"{CYAN}[+] Aligning 1950s data to modern control WCS...{RESET}")
    # Reproject: strictly align the 1950s WCS with the modern control pixel-to-pixel spatial matching
    data_1950_reprojected, footprint = reproject_interp((data_1950, wcs_1950), header_modern)
    
    # Fill NaNs from areas outside footprint with background level
    data_1950_reprojected = np.nan_to_num(data_1950_reprojected, nan=np.nanmedian(data_1950))
    data_modern = np.nan_to_num(data_modern, nan=np.nanmedian(data_modern))

    print(f"{CYAN}[+] Subtracting backgrounds...{RESET}")
    # Apply the photutils.background.Background2D estimator to both images
    bkg_estimator = MedianBackground()
    box_size = (50, 50) # Standard box size for background estimation
    
    # Check if dimensions are at least 50x50. If not, reduce box size.
    min_dim = min(data_modern.shape)
    if min_dim < 50:
        box_size = (max(1, min_dim//5), max(1, min_dim//5))

    bkg_1950 = Background2D(data_1950_reprojected, box_size, bkg_estimator=bkg_estimator)
    bkg_modern = Background2D(data_modern, box_size, bkg_estimator=bkg_estimator)

    data_1950_bkgsub = data_1950_reprojected - bkg_1950.background
    data_modern_bkgsub = data_modern - bkg_modern.background

    print(f"{CYAN}[+] Isolating transients...{RESET}")
    # Subtract the aligned modern control array from the 1950s array
    diff_image = data_1950_bkgsub - data_modern_bkgsub

    # Flag remaining point sources with SNR > 5
    mean, median, std = sigma_clipped_stats(diff_image, sigma=3.0)
    
    daofind = DAOStarFinder(fwhm=3.0, threshold=5.0 * std)
    sources = daofind(diff_image - median)

    if sources is None:
        sources = []

    print(f"\n{CYAN}{BOLD}// TARGET ACQUISITION SUMMARY //{RESET}")
    print(f"{GREEN}[+] Found {len(sources)} candidate transients with SNR > 5{RESET}")
    print(f"{BOLD}{'RA (deg)':<15} {'Dec (deg)':<15} {'SNR':<10} {'P(A|D)':<10}{RESET}")
    print(f"{CYAN}" + "-" * 55 + f"{RESET}")

    fitter = fitting.LevMarLSQFitter()
    
    # Create an empty difference image for the residual to highlight surviving anomalies
    residual_anomalies_image = np.zeros_like(diff_image)

    for src in sources:
        x_c = src['xcentroid']
        y_c = src['ycentroid']
        peak = src['peak']
        snr = peak / std
        
        sky_coord = wcs_modern.pixel_to_world(x_c, y_c)
        ra = sky_coord.ra.deg
        dec = sky_coord.dec.deg
        
        # Extract small cutout for PSF fitting
        s = 5
        x_int, y_int = int(np.round(x_c)), int(np.round(y_c))
        y_min, y_max = max(0, y_int - s), min(diff_image.shape[0], y_int + s + 1)
        x_min, x_max = max(0, x_int - s), min(diff_image.shape[1], x_int + s + 1)
        
        cutout = diff_image[y_min:y_max, x_min:x_max]
        
        if cutout.shape[0] < 3 or cutout.shape[1] < 3:
            p_a_given_d = 0.001
            print(f"{YELLOW}{ra:<15.6f} {dec:<15.6f} {snr:<10.2f} {p_a_given_d:<10.4f} (edge){RESET}")
            continue

        # Fit 2D Gaussian
        y, x = np.mgrid[:cutout.shape[0], :cutout.shape[1]]
        init_guess = models.Gaussian2D(amplitude=np.max(cutout), x_mean=s, y_mean=s, x_stddev=1.5, y_stddev=1.5)
        
        fit_model = fitter(init_guess, x, y, cutout)
        
        residuals = cutout - fit_model(x, y)
        res_std = np.std(residuals)
        cut_std = np.std(cutout)
        
        fwhm_x = fit_model.x_stddev.value * 2.355
        fwhm_y = fit_model.y_stddev.value * 2.355
        
        is_cosmic_ray = fwhm_x < 1.0 or fwhm_y < 1.0
        
        # KODAK REVELATION TRAP: Emulsion defects (scratches, dust, fallout fogging) are highly irregular
        # and will not fit the Gaussian optical path of a true celestial object.
        is_irregular = (res_std / cut_std) > 0.5
        
        if is_cosmic_ray or is_irregular:
            p_a_given_d = 0.001
        else:
            # Grounded Prior: 1950s satellite population estimates establish a 1 in a million 
            # chance of intercepting an artificial orbital transient.
            prior_A = 1e-6 
            prob_snr = stats.norm.cdf(snr, loc=5, scale=2)
            likelihood_D_A = prob_snr
            # Using the survival function for accurate extreme-tail probabilities
            likelihood_D_notA = stats.norm.sf(snr, loc=5, scale=2) + 1e-9
            
            p_a_given_d = (likelihood_D_A * prior_A) / (likelihood_D_A * prior_A + likelihood_D_notA * (1 - prior_A))
            
            # Highlight surviving anomalies in the residual output image
            if p_a_given_d > 0.1:
                residual_anomalies_image[y_min:y_max, x_min:x_max] = cutout
                
        if p_a_given_d > 0.1:
            print(f"{RED}{BOLD}{ra:<15.6f} {dec:<15.6f} {snr:<10.2f} {p_a_given_d:<10.4f} [ANOMALY DETECTED]{RESET}")
        else:
            print(f"{GREEN}{ra:<15.6f} {dec:<15.6f} {snr:<10.2f} {p_a_given_d:<10.4f}{RESET}")

    print(f"\n{CYAN}[+] Saving residual FITS image highlighting localized anomalies...{RESET}")
    header_modern['HISTORY'] = 'Background subtracted, aligned, modern control subtracted.'
    hdu = fits.PrimaryHDU(residual_anomalies_image, header=header_modern)
    hdu.writeto('data/residual_anomalies.fits', overwrite=True)
    print(f"{CYAN}[SUCCESS] Saved as 'data/residual_anomalies.fits'{RESET}")
    
    # Generate tactical PNG from the saved FITS
    generate_tactical_png('data/residual_anomalies.fits', 'data/GLASS_HOUND_Target_XE325.png')

if __name__ == '__main__':
    main()
