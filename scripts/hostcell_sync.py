#!/usr/bin/env python3
"""Write or verify the HostCell header, footer and kit files of a project.

    python3 scripts/hostcell_sync.py ../CellSplit          # write
    python3 scripts/hostcell_sync.py ../CellSplit --check  # verify only

The project needs hostcell.json and an index.html with both marker pairs.
Only the kit files and the text between the markers are written. See DESIGN.md.
"""
import argparse
import html
import json
import re
import sys
from pathlib import Path

SOURCE = Path(__file__).resolve().parents[1] / "assets/brand"
KIT = ("hostcell.css", "hostcell.js", "signature.css", "signature.js", "shell.css")
# The same list and order in every program; each one leaves itself out.
SUITE = (("Clonalyzer", "Clonalyzer-2"), ("YSI Processor", "ysi-processor"),
         ("FlowJo Sweetspot", "flowjo-sweetspot-web"), ("PulseGrowth", "PulseGrowth"),
         ("CellSplit", "CellSplit"), ("BioReact Lite", "BioReact-Lite"))
REQUIRED = ("name", "subtitle", "repo", "citation", "mark")
OPTIONAL = ("version", "subtitle_more", "steps", "what", "how", "header_extra", "page", "kit",
            "animation", "logo_html", "license", "legacy_mark", "title_id", "footer_extra")


class ProjectError(Exception):
    """The project is not ready to receive the banners."""


def load_config(project):
    path = project / "hostcell.json"
    if not path.is_file():
        raise ProjectError(f"Missing {path}. DESIGN.md lists its fields.")
    config = json.loads(path.read_text(encoding="utf-8"))
    missing = [key for key in REQUIRED if not config.get(key) and not (key == "mark" and config.get("logo_html"))]
    unknown = sorted(set(config) - set(REQUIRED) - set(OPTIONAL))
    if missing or unknown:
        raise ProjectError(f"hostcell.json: missing {missing}, unknown {unknown}.")
    if config.get("animation", "shared") not in ("shared", "pending"):
        raise ProjectError("animation must be 'shared' or 'pending'.")
    return config


def step_markup(steps):
    if not steps:
        return ""
    buttons = []
    for number, (step_id, label) in enumerate(steps, 1):
        state = ' aria-current="step"' if number == 1 else " disabled"
        buttons.append(f'      <button id="{html.escape(step_id)}" type="button" class="step"{state}>'
                       f'<span class="step-dot">{number}</span>{html.escape(label)}</button>\n')
    line = '      <span class="step-line" aria-hidden="true"></span>\n'
    return ('    <nav class="stepper" aria-label="Analysis steps">\n' + line.join(buttons) + "    </nav>\n")


def render(config):
    """Return the header and footer markup of one project."""
    text = {key: html.escape(str(config[key])) for key in config if key not in ("steps", "header_extra", "footer_extra")}
    version, more = text.get("version", ""), text.get("subtitle_more", "")
    extra = config.get("header_extra", "")
    values = {
        "name": text["name"], "mark": text["mark"], "repo": text["repo"],
        "logo": config.get("logo_html") or f'<img src="{text["mark"]}" alt="" width="32" height="32" />',
        "title_id": f' id="{text["title_id"]}"' if config.get("title_id") else "",
        "citation": text["citation"], "subtitle": text["subtitle"],
        "version": f'<span class="brand-version">{version}</span>' if version else "",
        "subtitle_more": f"<span> {more}</span>" if more else "",
        "full_name": f"{text['name']} {version}".strip(),
        "steps": step_markup(config.get("steps")),
        "extra": f"      {extra}\n" if extra else "",
        "footer_extra": config.get("footer_extra", ""),
        "what": text.get("what", "About"), "how": text.get("how", "How it works"),
        "stage": ('<div class="sig-stage" data-sig-pending aria-hidden="true"></div>'
                  if config.get("animation") == "pending" else
                  '<div class="sig-stage"><div class="sig-plots" data-sig-plots role="img" '
                  'aria-label="Illustration: culture curves turn into rates, then into integrals and yields"></div>'
                  '<button type="button" class="sig-toggle" data-sig-toggle aria-label="Pause animation"></button></div>'),
        "license": (f'<li><a href="https://github.com/ebalderasr/{text["repo"]}/blob/main/'
                    f'{html.escape(config.get("license", "LICENSE"))}" target="_blank" '
                    'rel="noopener noreferrer">MIT</a></li>'
                    if config.get("license", "LICENSE") else ""),
        "suite": "".join(
            f'          <li><a href="https://ebalderasr.github.io/{repo}/" target="_blank" '
            f'rel="noopener noreferrer">{label}</a></li>\n' for label, repo in SUITE if repo != config["repo"]),
    }
    return {part: re.sub(r"(?m)[ \t]+$", "", re.sub(r"\{\{(\w+)\}\}", lambda match: values[match[1]],
                         (SOURCE / f"{part}.html").read_text(encoding="utf-8")))
            for part in ("header", "footer")}


def place(page, blocks):
    """Return the page with the markup between each marker pair replaced."""
    for part, block in blocks.items():
        pattern = re.compile(rf"( *<!-- hostcell:{part} -->\n).*?( *<!-- /hostcell:{part} -->)", re.S)
        if len(pattern.findall(page)) != 1:
            raise ProjectError(f"index.html needs exactly one <!-- hostcell:{part} --> … "
                               f"<!-- /hostcell:{part} --> pair, each marker on its own line.")
        page = pattern.sub(lambda match: match[1] + block + match[2], page)
    return page


def mark_problems(path):
    """The logo rules a program can verify; the drawing itself needs a person's eye."""
    if not path.is_file():
        return [f"{path.name}: the logo is missing."]
    svg = path.read_text(encoding="utf-8").lower()
    rules = (
        ('viewbox="0 0 128 128"' in svg, 'use viewBox="0 0 128 128".'),
        (set(re.findall(r'stroke="(.*?)"', svg)) <= {"#1a73e8"} and "#1a73e8" in svg, "stroke only in #1a73e8."),
        (set(re.findall(r'fill="(.*?)"', svg)) == {"none"}, 'use fill="none" and no filled shapes.'),
        (set(re.findall(r'stroke-width="(.*?)"', svg)) == {"9", "5.5"}, "use stroke widths 9 (letter) and 5.5 (motif)."),
        ('stroke-linecap="round"' in svg and 'stroke-linejoin="round"' in svg, "use round caps and joins."),
        (not re.search(r"<(text|image|filter|lineargradient|radialgradient|style)\b", svg), "no text, images, gradients or filters."),
        ("<title>" in svg, "add a <title>."),
    )
    return [f"{path.name}: {message}" for passed, message in rules if not passed]


def check(project, config, page):
    """List every departure from the shared identity."""
    kit_dir = config.get("kit", "assets/brand")
    problems = []
    for name in KIT:
        copy = project / kit_dir / name
        if not copy.is_file() or copy.read_bytes() != (SOURCE / name).read_bytes():
            problems.append(f"{kit_dir}/{name}: missing or different from the kit.")
        if not re.search(rf'(href|src)="[^"]*{re.escape(kit_dir)}/{re.escape(name)}(\?[^"]*)?"', page):
            problems.append(f"The page does not load {kit_dir}/{name}.")
    if place(page, render(config)) != page:
        problems.append("The header or footer differs from the template. Run the sync.")
    for dialog in ("hc-about", "hc-how"):
        if not re.search(rf'<dialog[^>]*id="{dialog}"', page):
            problems.append(f'The page has no <dialog id="{dialog}">.')
    if len(re.findall(r"<footer\b", page)) != 1:
        problems.append("The page must have a single <footer>: remove the old one.")
    if config.get("mark"):
        if config.get("legacy_mark"):
            if not (project / config["mark"]).is_file():
                problems.append("The existing program icon is missing.")
        else:
            problems += mark_problems(project / config["mark"])
    license_file = project / config.get("license", "LICENSE") if config.get("license", "LICENSE") else None
    if license_file and (not license_file.is_file() or "MIT License" not in license_file.read_text(encoding="utf-8")):
        problems.append("The footer links to an MIT LICENSE the project does not have. Ask the author.")
    if not (project / "CITATION.cff").is_file():
        problems.append("The footer links to CITATION.cff, which is missing.")
    worker = project / "sw.js"
    if worker.is_file():
        cached = worker.read_text(encoding="utf-8")
        problems += [f"sw.js does not cache {name}." for name in (*KIT, Path(config["mark"]).name) if name and name not in cached]
    return problems


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("project", type=Path)
    parser.add_argument("--check", action="store_true", help="verify without writing")
    args = parser.parse_args(argv)
    project = args.project.resolve()
    try:
        config = load_config(project)
        page_path = project / config.get("page", "index.html")
        page = page_path.read_text(encoding="utf-8")
        if not args.check:
            page = place(page, render(config))  # validates the markers before anything is written
            kit_dir = project / config.get("kit", "assets/brand")
            kit_dir.mkdir(parents=True, exist_ok=True)
            if kit_dir != SOURCE:
                for name in KIT:
                    (kit_dir / name).write_bytes((SOURCE / name).read_bytes())
            page_path.write_text(page, encoding="utf-8")
        problems = check(project, config, page)
    except (ProjectError, OSError, json.JSONDecodeError) as error:
        print(f"Not applied: {error}", file=sys.stderr)
        return 2
    for problem in problems:
        print(f"- {problem}")
    print(f"{config['name']}: {len(problems)} pending" if problems else f"{config['name']}: matches the HostCell identity")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
