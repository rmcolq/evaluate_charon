#!/usr/bin/env python3
"""Download one file (https://, http://, ftp:// or s3://bucket/key of a public bucket), checking its md5 when one is
given, for the pipeline's download processes (modules/downloads.nf). Standard library only.

The file is written to <out>.part and renamed to <out> only once it is complete and its md5 matches, so a failed or
interrupted download leaves no <out> and the task fails; -resume retries it. Each attempt is retried a few times
with a pause, resuming where it stopped when the server supports byte ranges.

--md5 is either the digest itself (32 hex characters) or the URL of a checksum file in md5sum format
("<digest>  <name>", one or more lines): the line naming the downloaded file is used, or the first line.

  fetch.py --url s3://human-pangenomics/working/HPRC/HG00621/assemblies/release2/HG00621_mat_hprc_r2_v1.0.1.fa.gz \\
      --md5 s3://human-pangenomics/working/HPRC/HG00621/assemblies/release2/HG00621_mat_hprc_r2_v1.0.1.fa.gz.md5 \\
      --out HG00621_mat_hprc_r2_v1.0.1.fa.gz
"""
import argparse
import hashlib
import os
import re
import sys
import time
import urllib.error
import urllib.request

CHUNK = 1 << 20
HEX32 = re.compile(r"^[0-9a-fA-F]{32}$")


def https_url(url):
    """s3://bucket/key as the bucket's public https URL; other URLs unchanged."""
    if url.startswith("s3://"):
        bucket, _, key = url[len("s3://"):].partition("/")
        return f"https://{bucket}.s3.amazonaws.com/{key}"
    return url


def basename(url):
    return re.sub(r"\?.*$", "", url).rstrip("/").rsplit("/", 1)[-1]


def read_text(url, attempts=5, pause=10):
    for attempt in range(1, attempts + 1):
        try:
            with urllib.request.urlopen(https_url(url), timeout=120) as r:
                return r.read().decode()
        except (urllib.error.URLError, OSError) as e:
            if attempt == attempts:
                raise
            print(f"{url}: {e}; retry {attempt}", file=sys.stderr)
            time.sleep(pause)


def expected_md5(md5, name):
    """The digest from --md5: itself, or the matching line of a checksum file at that URL."""
    if not md5:
        return None
    if HEX32.match(md5):
        return md5.lower()
    lines = [line.split() for line in read_text(md5).splitlines() if line.strip()]
    for parts in lines:
        if len(parts) >= 2 and os.path.basename(parts[-1].lstrip("*")) == name and HEX32.match(parts[0]):
            return parts[0].lower()
    for parts in lines:
        if parts and HEX32.match(parts[0]):
            return parts[0].lower()
    raise SystemExit(f"no md5 digest in {md5}")


def download(url, part, attempts=5, pause=30):
    """Into part, resuming a partial file with a Range request when the server allows it."""
    for attempt in range(1, attempts + 1):
        have = os.path.getsize(part) if os.path.exists(part) else 0
        request = urllib.request.Request(https_url(url))
        if have:
            request.add_header("Range", f"bytes={have}-")
        try:
            with urllib.request.urlopen(request, timeout=300) as r:
                mode = "ab" if have and r.status == 206 else "wb"
                with open(part, mode) as f:
                    while True:
                        block = r.read(CHUNK)
                        if not block:
                            break
                        f.write(block)
            return
        except urllib.error.HTTPError as e:
            if e.code == 416 and have:      # already complete
                return
            if attempt == attempts or e.code in (403, 404):
                raise
            print(f"{url}: {e}; retry {attempt}", file=sys.stderr)
        except (urllib.error.URLError, OSError) as e:
            if attempt == attempts:
                raise
            print(f"{url}: {e}; retry {attempt}", file=sys.stderr)
        time.sleep(pause)


def file_md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(CHUNK), b""):
            h.update(block)
    return h.hexdigest()


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--url", required=True)
    ap.add_argument("--out", help="default: the URL's file name")
    ap.add_argument("--md5", default="", help="the md5 digest, or the URL of an md5sum-format checksum file")
    args = ap.parse_args(argv)
    out = args.out or basename(args.url)
    want = expected_md5(args.md5, basename(args.url))
    part = out + ".part"
    download(args.url, part)
    if want:
        got = file_md5(part)
        if got != want:
            os.remove(part)
            raise SystemExit(f"md5 mismatch for {args.url}: expected {want}, got {got}")
        print(f"{out}: md5 {got} OK")
    os.replace(part, out)
    print(f"downloaded {args.url} to {out} ({os.path.getsize(out)} bytes)")


if __name__ == "__main__":
    main()
