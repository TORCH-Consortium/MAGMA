#!/bin/bash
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
set -uex

TBPROFILER_VERSION=7.0.1
DOCKER_NAMESPACE="ghcr.io/torch-consortium/magma"

CONTAINER_NAME="$DOCKER_NAMESPACE/biocontainer-tbprofiler:$TBPROFILER_VERSION"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

echo "Building container: $CONTAINER_NAME"

docker build -t "$CONTAINER_NAME" "$SCRIPT_DIR"

# Publish only after successful validation.
# docker push "$CONTAINER_NAME"
