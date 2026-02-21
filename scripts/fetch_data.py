import sys
import os
import logging
from astropy.config import set_temp_cache
from astropy import units as u
from astropy.coordinates import SkyCoord
from astroquery.skyview import SkyView
import astroquery

# Configure local cache to avoid permission errors
local_cache_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '.astropy_cache')
os.makedirs(local_cache_dir, exist_ok=True)
os.environ['XDG_CACHE_HOME'] = local_cache_dir
os.environ['XDG_CONFIG_HOME'] = local_cache_dir
os.environ['ASTROPY_CACHE_DIR'] = local_cache_dir
astroquery.skyview.SkyView.cache_location = os.path.join(local_cache_dir, 'astroquery', 'SkyView')

# Configure minimal logging for terminal output verifiable check
logging.basicConfig(level=logging.INFO, format='%(levelname)s: %(message)s')

def fetch_poss_data():
    """
    Fetches POSS-I and POSS-II FITS files for the specified coordinates using SkyView.
    """
    # Target Center Parameters
    ra_deg = 212.9291
    dec_deg = 26.8311
    radius_arcmin = 15.0

    target_coord = SkyCoord(ra=ra_deg*u.degree, dec=dec_deg*u.degree, frame='icrs')
    radius = radius_arcmin * u.arcmin

    surveys = ['DSS1 Red', 'DSS2 Red']
    
    logging.info(f"Targeting: RA={ra_deg}, Dec={dec_deg} (ICRS) | Radius={radius_arcmin} arcmin")
    logging.info(f"Surveys: {surveys}")
    
    try:
        logging.info("Initiating SkyView query. Expect external network activity...")
        
        # astroquery fetch
        images = SkyView.get_images(
            position=target_coord,
            survey=surveys,
            radius=radius,
            cache=False # Force download to ensure fresh pull
        )
        
        if len(images) != 2:
            logging.error(f"Expected 2 images, retrieved {len(images)}.")
            sys.exit(1)
            
        logging.info("Query successful. Processing returned HDULists.")
        
        poss1_hdu = images[0][0]
        poss2_hdu = images[1][0]
        
        # Save to local directory
        file1 = 'data/XE325_POSS1_1950_transients.fits'
        file2 = 'data/Control_POSS2_modern.fits'
        
        poss1_hdu.writeto(file1, overwrite=True)
        logging.info(f"Saved DSS1 Red image to: {file1}")
        
        poss2_hdu.writeto(file2, overwrite=True)
        logging.info(f"Saved DSS2 Red image to: {file2}")
        
        logging.info("OSINT retrieval pipeline completed successfully.")
        
    except Exception as e:
        logging.error(f"Data retrieval failed: {e}")
        sys.exit(1)

if __name__ == '__main__':
    fetch_poss_data()
