"""selcheck: selection-consistent robustness checks for astronomical catalogues."""
__version__ = "0.1.0"

from .catalogue import Catalogue
from .cuts import Category, Cut, TimeWindow, Threshold, DropOne, RandomSubset, Custom
from .estimators import make_powerlaw_estimator, make_weighted_slope_estimator, make_ols_slope_estimator
from .report import Report, VERDICT_THRESHOLDS
from .simulate import simulate_catalogue, simulate_survey_catalogue, simulate_horizon_catalogue
from .study import Study

__all__ = ["make_ols_slope_estimator", "simulate_horizon_catalogue", "Catalogue", "Category", "make_weighted_slope_estimator", "simulate_survey_catalogue", "Cut", "TimeWindow", "Threshold", "DropOne", "RandomSubset", "Custom",
           "make_powerlaw_estimator", "Report", "VERDICT_THRESHOLDS", "simulate_catalogue", "Study"]
