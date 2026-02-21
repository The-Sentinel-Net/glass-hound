import numpy as np
import scipy.stats as stats
from astropy.wcs import WCS
from cross_plate_correlator import extract_candidates
from astropy.coordinates import SkyCoord
import astropy.units as u

def test_math(snr_val):
    prior_A = 1e-6
    prob_snr = stats.norm.cdf(snr_val, loc=5, scale=2)
    likelihood_D_A = prob_snr
    # Using the survival function for extreme precision in the tail
    likelihood_D_notA = stats.norm.sf(snr_val, loc=5, scale=2) + 1e-9
    p_a_given_d = (likelihood_D_A * prior_A) / (likelihood_D_A * prior_A + likelihood_D_notA * (1 - prior_A))
    print(f"SNR: {snr_val} -> P(A|D): {p_a_given_d*100:.2f}%")

test_math(5)
test_math(10)
test_math(15)
test_math(20)

