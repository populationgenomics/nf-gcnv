"""
Print the next image tag, <VERSION>-<n>.

VERSION is read from the Dockerfile's `ENV VERSION=` line, and n is one more than the highest suffix already pushed for
it, in the images or images-archive registry. Adapted from cpg-flow-gcnv's.
"""

import json
import os
import re
import subprocess
import sys
from pathlib import Path

IMAGE_NAME = 'nf-gcnv'
REGISTRIES = [
    os.environ.get('GCP_BASE_IMAGE', 'australia-southeast1-docker.pkg.dev/cpg-common/images'),
    os.environ.get('GCP_BASE_ARCHIVE_IMAGE', 'australia-southeast1-docker.pkg.dev/cpg-common/images-archive'),
]


def dockerfile_version(path: Path) -> str:
    match = re.search(r'^\s*ENV\s+VERSION\s*=\s*(\S+)', path.read_text(), re.MULTILINE)
    if match is None:
        raise ValueError(f'{path} needs a version, as a line "ENV VERSION=x.y.z"')
    return match.group(1)


def existing_tags(image: str) -> list[str]:
    """
    Every tag on every digest of the image. An image that was never pushed lists as empty, so a failure here is a real
    one (auth, network), and is raised rather than risking reuse of a tag.
    """
    cmd = ['gcloud', 'container', 'images', 'list-tags', image, '--format=json']
    try:
        result = subprocess.run(cmd, capture_output=True, text=True, check=True)  # noqa: S603
    except subprocess.CalledProcessError as err:
        raise RuntimeError(f'Failed to list tags for {image}: {err.stderr}') from err
    return [tag for entry in json.loads(result.stdout) for tag in entry.get('tags', [])]


def next_tag(version: str, tags: list[str]) -> str:
    pattern = re.compile(rf'^{re.escape(version)}-(\d+)$')
    suffixes = [int(match.group(1)) for tag in tags if (match := pattern.match(tag))]
    return f'{version}-{max(suffixes, default=0) + 1}'


def main():
    version = dockerfile_version(Path('Dockerfile'))
    tags = [tag for registry in REGISTRIES for tag in existing_tags(f'{registry}/{IMAGE_NAME}')]
    tag = next_tag(version, tags)
    print(tag, file=sys.stderr)
    print(tag, end='')


if __name__ == '__main__':
    main()
