
#!/usr/bin/env python3

import argparse
import re
import os
import tomllib
from pathlib import Path

#PYPROJECT = Path(__file__).resolve().parent / "pyproject.toml"
PYPROJECT = Path('.') / "pyproject.toml"

LOCAL_SOURCES = {
    "sdssdb": [
        {
            "path": "$SDSS_SOFTWARE_DIR/sdssdb/main",
            "extras": ["sos", "sos_pin"],
        },
        {
            "path": "$SDSS_SOFTWARE_DIR/sdssdb/main",
            "extras": ["dev"],
        },
    ],
    "sdss-access": [
        {
            "path": "$SDSS_SOFTWARE_DIR/sdss_access/main",
            "extras": ["dev"],
        },
    ],
    "sdss-tree": [
        {
            "path": "$SDSS_SOFTWARE_DIR/tree/main",
            "extras": ["dev"],
        },
    ],
    "sdsstools": [
        {
            "path": "$SDSS_SOFTWARE_DIR/sdsstools/main",
            "extras": ["dev"],
        },
    ],
    "sdss-semaphore": [
        {
            "path": "$SDSS_SOFTWARE_DIR/semaphore/main",
            "extras": ["dev"],
        },
    ],
    "pyxcsao": [
        {
            "path": "$SDSS_SOFTWARE_DIR/pyxcsao/main",
            "extras": ["dev"],
        },
    ],
    "astro-pyvista": [
        {
            "path": "$SDSS_SOFTWARE_DIR/pyvista/main",
            "extras": ["sos", "sos_pin", "dev"],
        },
    ],
   "bossnet": [
        {
            "path": "$SDSS_SOFTWARE_DIR/bossnet/DAP",
            "extras": ["dev"],
        },
   ],
   "lineforest": [
        {
            "path": "$SDSS_SOFTWARE_DIR/lineforest/DAP",
            "extras": ["dev"],
        },
    ],
}


GIT_SOURCES = {
    # "astro-pyvista": {
    #     "git": "https://github.com/holtzmanjon/pyvista.git",
    #     "tag": "0.4.3",
    # },
    "PyAstronomy": {
        "git": "https://github.com/sczesla/PyAstronomy.git",
        "rev": "ed5065fe057364495f8df79c0a990aaf15d67414",
    },
    "sdss-slurm": {
        "git": "ssh://git@github.com/sdss/slurm.git",
        "rev": "sdss6",
    },
    "sdss-semaphore": {
        "git": "ssh://git@github.com/sdss/semaphore.git",
        "rev": "sdss6",
    },
}


def format_source(package, source):
    """Format a uv source as a TOML inline table."""
    values = ", ".join(
        f'{key} = "{value}"' if not isinstance(value, bool)
        else f'{key} = {str(value).lower()}'
        for key, value in source.items()
    )
    return f'{package} = {{ {values} }}'



def switch_sources(environment):
    text = PYPROJECT.read_text()

    sources = {}

    # Keep Git sources as defaults.
    for package, source in GIT_SOURCES.items():
        sources[package] = [source.copy()]

    # Add existing local paths for the selected environment.
    for package, configurations in LOCAL_SOURCES.items():
        for config in configurations:
            if environment not in config["extras"]:
                continue

            path = Path(os.path.expandvars(os.path.expandvars(config["path"])))

            if not path.is_dir():
                print(f"Skipping {package}: {path} does not exist")
                continue

            for extra in config["extras"]:
                if extra != environment:
                    continue

                source = {
                    "path": str(path),
                    "editable": True,
                    "extra": extra,
                }

                # Local source takes priority for this extra.
                if package == "astro-pyvista" and environment != "dev" and package in GIT_SOURCES:
                    sources[package] = [
                        {**GIT_SOURCES[package], "extra": "dev"},
                        source,
                    ]
                else:
                    # sources.setdefault(package, []).append(source)
                    sources[package] = [source]

                print(f"Local ({extra}): {package} -> {path}")

    lines = ["[tool.uv.sources]"]

    for package, configurations in sources.items():
        if len(configurations) == 1:
            lines.append(format_source(package, configurations[0]))
        else:
            values = ",\n    ".join(
                "{ " + ", ".join(
                    f'{key} = "{value}"' if not isinstance(value, bool)
                    else f'{key} = {str(value).lower()}'
                    for key, value in config.items()
                ) + " }"
                for config in configurations
            )
            lines.append(f"{package} = [\n    {values},\n]")

    replacement = "\n".join(lines) + "\n"

    pattern = r"(?ms)^\[tool\.uv\.sources\]\s*\n.*?(?=^\[|\Z)"

    if not re.search(pattern, text):
        raise ValueError("Missing [tool.uv.sources] section")

    updated = re.sub(
        pattern,
        lambda match: replacement + "\n",
        text,
        count=1,
    )

    tomllib.loads(updated)
    PYPROJECT.write_text(updated)
    
    print(f"\nConfigured environment: {environment}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "environment",
        choices=["main", "dev", "sos", "sos_pin", "sdss6"],
    )
    parser.add_argument("--dev_dir",'--dd', default=None, help='Default development software location')
    args = parser.parse_args()

    if args.dev_dir is None:
        if args.environment in ["sos", "sos_pin"]:
            os.environ['SDSS_SOFTWARE_DIR'] = '/home/sdss5/software/'
        elif args.environment in ['sdss6']:
            SDSS_Softwaredir = os.getenv('SDSS_SOFTWARE_DIR', '$HOME/SDSS6/github/')
            os.environ['SDSS_SOFTWARE_DIR'] = SDSS_Softwaredir
            args.environment = 'dev'
        else:
            SDSS_Softwaredir = os.getenv('SDSS_SOFTWARE_DIR', '$HOME/github/')
            os.environ['SDSS_SOFTWARE_DIR'] = SDSS_Softwaredir
    else:
        os.environ['SDSS_SOFTWARE_DIR'] = args.dev_dir
    switch_sources(args.environment)
