# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""AdaptOSOP Benchmark Hub: FEM verification, optimisation and adaptive-mesh benchmarks."""
from .registry import REGISTRY, benchmark, provenance  # noqa: F401
from . import fem_benchmarks  # noqa: F401,E402  (registers benchmarks)


def load_all():
    from . import (advanced_benchmarks, coupled_benchmarks, dist_benchmarks, export_benchmarks,  # noqa: F401
                   ipopt_benchmarks, mfem_benchmarks,
                   crosscode_benchmarks, mma_benchmarks, nafems_benchmarks,
                   opt_benchmarks, opt_extended_benchmarks, physics_benchmarks)
    return REGISTRY
