#!/bin/bash
set -e
export DEBIAN_FRONTEND=noninteractive
curl -fsSL https://dl.openfoam.com/add-debian-repo.sh | bash
apt-get update
apt-get install -y --no-install-recommends openfoam2312-default=2312.260127-2 rsync python3-yaml python3-pip
apt-get install -y --no-install-recommends freecad python3-matplotlib python3-pytest python3-scipy
