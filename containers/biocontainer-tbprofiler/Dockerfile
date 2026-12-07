##
## Copyright (c) 2021-2024 MAGMA pipeline authors, see https://doi.org/10.1371/journal.pcbi.1011648
##
## This file is part of MAGMA pipeline, see https://github.com/TORCH-Consortium/MAGMA
##
## For quick overview of GPL-3 license, please refer
## https://www.tldrlegal.com/license/gnu-general-public-license-v3-gpl-3
##
## - You MUST keep this license with original authors in your copy
## - You MUST acknowledge the original source of this software
## - You MUST state significant changes made to the original software
##
## This program is free software: you can redistribute it and/or modify
## it under the terms of the GNU General Public License as published by
## the Free Software Foundation, either version 3 of the License, or
## (at your option) any later version.
##
## This program is distributed in the hope that it will be useful,
## but WITHOUT ANY WARRANTY; without even the implied warranty of
## MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
## GNU General Public License for more details.
##
## You should have received a copy of the GNU General Public License
## along with this program . If not, see <http://www.gnu.org/licenses/>.
##
FROM quay.io/biocontainers/tb-profiler:7.0.1--pyhdfd78af_0@sha256:ea8f659aa9bc30c161445ef70f6afef2a7e75c4fc678ef793dd46195dec2c38f AS base

FROM base AS tbprofiler

# Compile the MAGMA-specific WHO v3 database using TBProfiler 7.0.1.
# Pin the database source commit for reproducibility.

RUN tb-profiler update_tbdb \
    --repo https://github.com/jodyphelan/tbdb.git \
    --branch MAGMA \
    --commit eeb27ae6f90b7e874a2840fe7a48dfbfde96b521 \
    --prefix who_v3 \
    --force \
    --logging DEBUG
