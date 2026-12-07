"""interlab: precision statistics and outlier tests for an inter-laboratory study."""
from .core import (Precision, TestResult, by_material, cochran, cochran_critical, grubbs, grubbs_critical, horwitz_sd,
                   outlier_tests, precision, read_results)

__version__ = "0.1.0"
__all__ = ["Precision", "TestResult", "by_material", "cochran", "cochran_critical", "grubbs", "grubbs_critical",
           "horwitz_sd", "outlier_tests", "precision", "read_results", "__version__"]
