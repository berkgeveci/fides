#!/bin/sh

# System cmake/ninja are required for building dependencies

# Install build requirements
apt-get update -y
apt-get install build-essential sudo curl \
                ninja-build \
                git git-lfs vim \
                clang \
                libbz2-dev \
                python3-dev \
                python3-numpy \
                python3-pip \
                -y
git lfs install
