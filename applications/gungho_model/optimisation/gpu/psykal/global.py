##############################################################################
# (c) Crown copyright 2026 Met Office. All rights reserved.
# The file LICENCE, distributed with this code, contains details of the terms
# under which the code may be used.
##############################################################################
"""
PSyclone transformation script that runs the gungho_model loops on a GPU.

Set LFRIC_OFFLOAD_DIRECTIVES to choose how the loops are written.
"""
from gpu_offload import RESOLVE_IMPORTS, trans  # noqa: F401
