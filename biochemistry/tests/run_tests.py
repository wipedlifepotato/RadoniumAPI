#!/usr/bin/env python3
"""
Test runner for the biochemistry module.

This script runs all tests for the biochemistry module with proper configuration
and reporting.
"""

import os
import sys
import argparse
from pathlib import Path

# Add the parent directory to the Python path
sys.path.insert(0, str(Path(__file__).parent.parent.parent))

# Import pytest configuration
import pytest


def create_test_config():
    """Create pytest configuration for biochemistry tests."""
    config = {
        "testpaths": ["."],
        "python_files": ["test_*.py"],
        "python_classes": ["Test*"],
        "python_functions": ["test_*"],
        "addopts": [
            "--verbose",
            "--tb=short",
            "--strict-markers",
            "--disable-warnings",
            "--color=yes",
            "--durations=10"
        ],
        "markers": [
            "slow: marks tests as slow (deselect with '-m \"not slow\"')",
            "integration: marks tests as integration tests",
            "unit: marks tests as unit tests",
            "models: marks tests for data models",
            "adapters: marks tests for database adapters",
            "pathways: marks tests for pathway analysis",
            "network: marks tests for network analysis",
            "balance: marks tests for reaction balancing",
            "organisms: marks tests for organism networks",
            "fba: marks tests for flux balance analysis"
        ],
        "filterwarnings": [
            "ignore::DeprecationWarning",
            "ignore::PendingDeprecationWarning"
        ]
    }
    return config


def run_tests(test_type=None, verbose=False, coverage=False):
    """
    Run tests for the biochemistry module.
    
    Args:
        test_type (str, optional): Type of tests to run ('unit', 'integration', 'all')
        verbose (bool): Enable verbose output
        coverage (bool): Enable coverage reporting
    """
    # Create test configuration
    config = create_test_config()
    
    # Build pytest arguments
    args = []
    
    if verbose:
        args.extend(["-v", "-s"])
    
    if coverage:
        args.extend([
            "--cov=.",
            "--cov-report=html",
            "--cov-report=term-missing",
            "--cov-fail-under=80"
        ])
    
    # Add test type filter
    if test_type == "unit":
        args.extend(["-m", "unit"])
    elif test_type == "integration":
        args.extend(["-m", "integration"])
    elif test_type == "models":
        args.extend(["-m", "models"])
    elif test_type == "adapters":
        args.extend(["-m", "adapters"])
    elif test_type == "pathways":
        args.extend(["-m", "pathways"])
    elif test_type == "network":
        args.extend(["-m", "network"])
    elif test_type == "balance":
        args.extend(["-m", "balance"])
    elif test_type == "organisms":
        args.extend(["-m", "organisms"])
    elif test_type == "fba":
        args.extend(["-m", "fba"])
    
    # Add test directory
    args.append(".")
    
    # Run tests
    exit_code = pytest.main(args)
    return exit_code


def main():
    """Main function."""
    parser = argparse.ArgumentParser(description="Run biochemistry module tests")
    parser.add_argument(
        "--type",
        choices=["unit", "integration", "models", "adapters", "pathways", 
                "network", "balance", "organisms", "fba", "all"],
        default="all",
        help="Type of tests to run"
    )
    parser.add_argument(
        "--verbose",
        action="store_true",
        help="Enable verbose output"
    )
    parser.add_argument(
        "--coverage",
        action="store_true",
        help="Enable coverage reporting"
    )
    parser.add_argument(
        "--exitfirst",
        action="store_true",
        help="Exit on first failure"
    )
    
    args = parser.parse_args()
    
    # Add exitfirst option if requested
    if args.exitfirst:
        import pytest
        pytest.exitfirst = True
    
    # Run tests
    print(f"Running {args.type} tests for biochemistry module...")
    
    exit_code = run_tests(
        test_type=args.type if args.type != "all" else None,
        verbose=args.verbose,
        coverage=args.coverage
    )
    
    if exit_code == 0:
        print("\n✅ All tests passed!")
    else:
        print("\n❌ Some tests failed!")
    
    sys.exit(exit_code)


if __name__ == "__main__":
    main()