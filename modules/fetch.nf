// One file downloaded into <store_dir>/<subdir>/<name> (storeDir: a later run with the same --store_dir skips the
// task), md5-checked when md5 is given (a digest, or the URL of an md5sum-format checksum file). bin/fetch.py writes
// <name>.part and renames it only when complete and checked, so a failed download fails the task and stores
// nothing; -resume retries it. Included under several names (modules/downloads.nf), one per kind of input.
process download {
    label "process_single"
    tag "${name}"
    storeDir { "${params.store_dir}/${subdir}" }
    container 'community.wave.seqera.io/library/simplesam_numpy_pandas_pip_taxoniq:3af1649bdaf86fca'
    maxForks params.max_downloads

    input:
    tuple val(key), val(subdir), val(url), val(md5), val(name)

    output:
    tuple val(key), path(name)

    script:
    """
    ${ca_bundle()}
    fetch.py --url '${url}' --md5 '${md5 ?: ''}' --out '${name}'
    """

    stub:
    """
    echo "stub of ${url}" > '${name}'
    """
}

// Points https clients (python, curl/htslib) at a CA bundle if the container has one where conda images keep it
def ca_bundle() {
    return 'for c in /usr/local/ssl/cacert.pem /opt/conda/ssl/cacert.pem /etc/ssl/certs/ca-certificates.crt; do if [ -f "$c" ]; then export CURL_CA_BUNDLE="$c" SSL_CERT_FILE="$c"; break; fi; done'
}

// The file name a URL is stored under
def url_name(String url) {
    return url.replaceAll(/\?.*$/, '').tokenize('/').last()
}

def is_url(value) {
    return value.toString().contains('://')
}
