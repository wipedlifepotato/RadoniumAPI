"""
Test suite for the biochemistry module.

This package contains comprehensive tests for all components of the
biochemistry module, including data models, adapters, pathway analysis,
network analysis, and FBA functionality.
"""

import pytest
from . import test_models
from . import test_adapters
from . import test_pathways
from . import test_network
from . import test_balance
from . import test_organisms
from . import test_fba