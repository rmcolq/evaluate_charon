# Charon v1.2.0 exactly as released, plus seqkit 2.14.0, for --evaluate_host: the host reads charon calls are sampled
# with seqkit inside charon's own task (host_reduce in modules/utils.nf), and charon's image has no seqkit. Built on
# the published image rather than from charon's Dockerfile, so the charon binary is the released one, byte for byte.
#
#   docker build --platform linux/amd64 -t rmcolq/charon:v1.2.0-seqkit containers/charon_seqkit
#   docker push rmcolq/charon:v1.2.0-seqkit
#
# then set charon_container in conf/params.config to docker.io/rmcolq/charon:v1.2.0-seqkit.
FROM rmcolq/charon:v1.2.0

RUN curl -fsSL https://github.com/shenwei356/seqkit/releases/download/v2.14.0/seqkit_linux_amd64.tar.gz \
        | tar -xz -C /usr/local/bin \
    && seqkit version
