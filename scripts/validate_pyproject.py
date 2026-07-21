from __future__ import annotations

import sys
import tomllib
from pathlib import Path

PROJECT_URL_LABEL_MAX_LENGTH = 32


def main() -> int:
    pyproject_path = Path("pyproject.toml")
    data = tomllib.loads(pyproject_path.read_text(encoding="utf-8"))

    errors: list[str] = []

    project = data.get("project")
    if not isinstance(project, dict):
        errors.append("[project] table is required")
    else:
        urls = project.get("urls", {})
        if not isinstance(urls, dict):
            errors.append("[project.urls] must be a table")
        else:
            for label, url in urls.items():
                if len(label) > PROJECT_URL_LABEL_MAX_LENGTH:
                    errors.append(
                        "[project.urls] label "
                        f"{label!r} is {len(label)} characters; "
                        f"maximum is {PROJECT_URL_LABEL_MAX_LENGTH}"
                    )
                if not isinstance(url, str) or not url.startswith(("http://", "https://")):
                    errors.append(f"[project.urls] {label!r} must be an HTTP(S) URL")

    if errors:
        for error in errors:
            print(f"ERROR: {error}", file=sys.stderr)
        return 1

    print(f"Valid project metadata: {pyproject_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
