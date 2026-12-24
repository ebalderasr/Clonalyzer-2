"""The shared identity: banners come from the templates and drift is reported."""
import json
import re
import shutil
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import hostcell_sync as sync  # noqa: E402

CONFIG = {"name": "CellSplit", "subtitle": "Cell passaging", "subtitle_more": "from counts & volumes",
          "repo": "CellSplit", "citation": "CellSplit: passaging", "mark": "assets/brand/program-mark.svg"}


@pytest.fixture
def project(tmp_path):
    (tmp_path / "assets/brand").mkdir(parents=True)
    shutil.copy(ROOT / "assets/brand/starter.html", tmp_path / "index.html")
    shutil.copy(ROOT / "assets/brand/clonalyzer-mark.svg", tmp_path / "assets/brand/program-mark.svg")
    shutil.copy(ROOT / "LICENSE", tmp_path)
    shutil.copy(ROOT / "CITATION.cff", tmp_path)
    (tmp_path / "hostcell.json").write_text(json.dumps(CONFIG), encoding="utf-8")
    return tmp_path


def test_clonalyzer_matches_its_own_kit():
    assert sync.main([str(ROOT), "--check"]) == 0


def test_starter_receives_both_banners(project):
    assert sync.main([str(project)]) == 0
    page = (project / "index.html").read_text(encoding="utf-8")
    assert "{{" not in page and "from counts &amp; volumes" in page
    assert 'class="stepper"' not in page
    assert "github.io/Clonalyzer-2/" in page and "github.io/CellSplit/" not in page
    assert sync.main([str(project)]) == 0
    assert (project / "index.html").read_text(encoding="utf-8") == page


def test_steps_follow_the_configuration(project):
    block = sync.render({**CONFIG, "steps": [["a", "Setup"], ["b", "Results"]]})["header"]
    assert block.count('class="step"') == 2 and block.count("step-line") == 1
    assert block.count("aria-current") == 1 and block.count("disabled") == 1


@pytest.mark.parametrize("name, old, new", [
    ("index.html", "Instituto de Biotecnología", "Institute"),
    ("assets/brand/signature.css", "#10191f", "#000000"),
    ("assets/brand/program-mark.svg", 'stroke-width="9"', 'stroke-width="4"'),
])
def test_drift_is_reported(project, capsys, name, old, new):
    sync.main([str(project)])
    path = project / name
    text = path.read_text(encoding="utf-8")
    assert old in text
    path.write_text(text.replace(old, new), encoding="utf-8")
    capsys.readouterr()
    assert sync.main([str(project), "--check"]) == 1
    assert "1 pending" in capsys.readouterr().out
    assert new in path.read_text(encoding="utf-8")


def test_offline_cache_must_include_the_kit(project, capsys):
    (project / "sw.js").write_text("const ASSETS = [];", encoding="utf-8")
    assert sync.main([str(project)]) == 1
    assert "sw.js does not cache signature.js" in capsys.readouterr().out


def test_missing_markers_write_nothing(project):
    page = "<html><footer>Old</footer></html>"
    (project / "index.html").write_text(page, encoding="utf-8")
    assert sync.main([str(project)]) == 2
    assert (project / "index.html").read_text(encoding="utf-8") == page
    assert not (project / "assets/brand/hostcell.css").exists()


def test_design_guide_quotes_the_real_values():
    guide = (ROOT / "DESIGN.md").read_text(encoding="utf-8")
    kit = (ROOT / "assets/brand/hostcell.css").read_text(encoding="utf-8")
    tokens = re.findall(r"^\| `(--[\w-]+)` \| `(#\w+)` \|", guide, re.M)
    assert len(tokens) > 10
    assert [token for token in tokens if f"{token[0]}: {token[1]};" not in kit] == []
    classes = set(re.findall(r"`\.([\w-]+)`", guide.split("## 5. Componentes")[1].split("Patrones")[0]))
    assert [name for name in classes if f".{name}" not in kit] == []
    config = json.loads(re.search(r"```json\n(.*?)```", guide, re.S)[1])
    assert set(config) <= set(sync.REQUIRED) | set(sync.OPTIONAL)
    assert (ROOT / "assets/brand/clonalyzer-mark.svg").read_text(encoding="utf-8").strip() in guide


def test_pending_illustration_has_no_empty_pause_control():
    footer = sync.render({**CONFIG, 'animation': 'pending', 'license': ''})['footer']
    assert 'data-sig-pending' in footer
    assert 'data-sig-plots' not in footer
    assert 'data-sig-toggle' not in footer
    assert 'MIT License' not in footer
    assert 'data-sig-cite' in footer


def test_existing_title_translation_hook_is_preserved():
    header = sync.render({**CONFIG, 'title_id': 'heroTitle'})['header']
    assert '<h1 id="heroTitle">CellSplit</h1>' in header


def test_language_controls_belong_to_the_footer():
    blocks = sync.render({**CONFIG,
                          'header_extra': '<button id="clear">Clear</button>',
                          'footer_extra': '<button id="lang-en">EN</button>'})
    assert 'id="clear"' in blocks['header']
    assert 'id="lang-en"' not in blocks['header']
    assert blocks['footer'].count('id="lang-en"') == 1
    assert 'class="sig-language"' in blocks['footer']


def test_clonalyzer_mounts_its_original_animation():
    blocks = sync.render(sync.load_config(ROOT))
    assert 'data-sig-plots' in blocks['footer']
    assert 'data-sig-toggle' in blocks['footer']
    assert 'data-sig-pending' not in blocks['footer']
