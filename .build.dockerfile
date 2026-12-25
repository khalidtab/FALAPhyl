FROM snakemake/snakemake:v7.32.4
WORKDIR ../../
# Fail the build if any step of a piped command fails (otherwise `| tee` hides conda env errors)
SHELL ["/bin/bash", "-o", "pipefail", "-c"]

# Conda environments first. These layers depend only on workflow/envs and workflow/build.snakefile,
# so a push that changes neither reuses them from the build cache instead of recreating every env.
# Snakemake 7 names each env folder /.snakemake/conda/<md5>_ from that folder's path and the bytes
# of the env's .yaml and .post-deploy.sh, so the folders match what the rules look for at run time.
# Post-deploy scripts can only use files in workflow/envs: the rest of the code is copied in later.
# build.snakefile's rules only need a file called "snakefile" as a placeholder input.
# If a pin file fails, Snakemake makes the env from its .yaml, with other versions, and goes on. The grep stops the
# build then: otherwise every later image would get that env from the cache.
COPY workflow/envs ./workflow/envs
COPY workflow/build.snakefile ./build.snakefile
RUN touch ./snakefile && \
    snakemake snakefile.final --use-conda --cores all --conda-create-envs-only --snakefile  ./build.snakefile 2>&1 | tee -a FALAPhyl_environments.txt && \
    ! grep "Failed to install conda environment from pin file" FALAPhyl_environments.txt && \
    rm ./build.snakefile && conda clean -a -y && rm ./snakefile

# Build from the checked-out code (whichever branch triggered the build), not a fresh clone of master
COPY . ./FALAPhyl

RUN rm ./FALAPhyl/workflow/build.snakefile && \
    cp -r FALAPhyl/workflow/. ./workflow/ && cp FALAPhyl/data/falaphyl.yaml ./falaphyl.yaml && cp FALAPhyl/FALAPhyl_metadata.txt ./FALAPhyl_metadata.txt && \
    cp FALAPhyl/LICENSE ./LICENSE && \
    cp FALAPhyl/README.md ./README.md && \
    cp FALAPhyl/FALAPhyl.png ./FALAPhyl.png && \
    rm -r FALAPhyl

COPY start.sh /usr/local/bin/start
RUN chmod +x /usr/local/bin/start
CMD ["/usr/local/bin/start"]
