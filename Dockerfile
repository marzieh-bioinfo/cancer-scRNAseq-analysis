FROM python:3.10-slim

WORKDIR /app

# Install system dependencies
# python3-dev and gcc are needed to compile some Python packages (e.g. leidenalg, pynndescent)
# libhdf5-dev is required for reading .h5 files (10x Genomics format)
# procps is useful for debugging inside the container
RUN apt-get update && apt-get install -y \
    build-essential \
    gcc \
    python3-dev \
    libgl1 \
    libglib2.0-0 \
    libhdf5-dev \
    pkg-config \
    procps \
    unzip \
    wget \
    && rm -rf /var/lib/apt/lists/*

# Upgrade pip first to avoid version conflicts
RUN pip install --upgrade pip

# Install Python packages in logical groups
# Pin scanpy to a stable version that includes all required sub-dependencies
RUN pip install --no-cache-dir \
    "scanpy>=1.9" \
    anndata \
    numpy \
    pandas \
    scipy \
    matplotlib \
    seaborn

# Install clustering and dimensionality reduction backends
# leidenalg: the Leiden algorithm used by scanpy for clustering
# umap-learn: the UMAP dimensionality reduction used by scanpy.tl.umap()
# igraph: graph library required by leidenalg
# pynndescent: fast nearest neighbor search (required by umap-learn)
RUN pip install --no-cache-dir \
    leidenalg \
    umap-learn \
    igraph \
    pynndescent

# Install Jupyter Lab (better than classic Jupyter for research work)
RUN pip install --no-cache-dir \
    jupyterlab \
    ipywidgets

# Create a directory for your notebooks and data
RUN mkdir -p /app/notebooks /app/data /app/results

# Expose Jupyter port
EXPOSE 8888

# Start Jupyter Lab when container runs
# --ip=0.0.0.0 allows connections from outside the container
# --no-browser because there is no browser inside the container
# --allow-root because the container runs as root by default
CMD ["jupyter", "lab", "--ip=0.0.0.0", "--port=8888", "--no-browser", "--allow-root", "--notebook-dir=/app/notebooks"]