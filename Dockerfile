# The image every nf-stripy task runs in, except RUN_STRIPY (images/stripy): the scripts in bin/, which Nextflow
# stages into each task, need metamist and cpg-utils (nf_base), plus jinja2 (index), loguru (reports), and
# pysam and tabix (joint call)
FROM australia-southeast1-docker.pkg.dev/cpg-common/images/nf_base:5.8.1-1

RUN apt-get update -y && \
    apt-get install -y --no-install-recommends tabix && \
    rm -r /var/lib/apt/lists/* && \
    pip install --no-cache-dir jinja2 loguru pysam
