import csv
import os
from astropy.io import fits
from astropy.wcs import WCS
import sys
import logging

# Configure local cache to avoid permission errors
local_cache_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '.astropy_cache')
os.makedirs(local_cache_dir, exist_ok=True)
os.environ['XDG_CACHE_HOME'] = local_cache_dir
os.environ['XDG_CONFIG_HOME'] = local_cache_dir
os.environ['ASTROPY_CACHE_DIR'] = local_cache_dir

logging.basicConfig(level=logging.INFO, format='%(levelname)s: %(message)s')

def verify_fits(files):
    """
    Reads headers, prints WCS info, and generates metadata manifest.
    """
    metadata = []
    
    for filename in files:
        try:
            logging.info(f"Opening FITS file: {filename}")
            with fits.open(filename) as hdul:
                header = hdul[0].header
                
                # Extract WCS
                wcs = WCS(header)
                logging.info(f"--- WCS Information for {filename} ---")
                logging.info(wcs)
                logging.info("-" * 40)
                
                # Extract metadata
                # SkyView typically uses CRVAL1, CRVAL2 for RA/Dec if not explicitly keyworded as RA/DEC
                # DATE-OBS and SURVEY might need to be carefully parsed depending on SkyView's specific header returns
                # We'll extract them safely
                
                ra = header.get('CRVAL1', header.get('RA', 'UNKNOWN'))
                dec = header.get('CRVAL2', header.get('DEC', 'UNKNOWN'))
                date_obs = header.get('DATE-OBS', 'UNKNOWN')
                survey = header.get('SURVEY', 'UNKNOWN')
                
                metadata.append({
                    'File': filename,
                    'RA': ra,
                    'Dec': dec,
                    'Date of Observation': date_obs,
                    'Survey/Filter': survey
                })
                
        except Exception as e:
            logging.error(f"Failed to process {filename}: {e}")
            sys.exit(1)
            
    # Write CSV
    csv_file = 'data/metadata_manifest.csv'
    try:
        with open(csv_file, mode='w', newline='') as f:
            fieldnames = ['File', 'RA', 'Dec', 'Date of Observation', 'Survey/Filter']
            writer = csv.DictWriter(f, fieldnames=fieldnames)
            
            writer.writeheader()
            for row in metadata:
                writer.writerow(row)
                
        logging.info(f"Successfully generated metadata manifest: {csv_file}")
    except Exception as e:
        logging.error(f"Failed to write CSV: {e}")
        sys.exit(1)

if __name__ == '__main__':
    target_files = [
        'data/XE325_POSS1_1950_transients.fits',
        'data/Control_POSS2_modern.fits'
    ]
    verify_fits(target_files)
    logging.info("Directory fully prepped for Bayesian inference ingestion.")
