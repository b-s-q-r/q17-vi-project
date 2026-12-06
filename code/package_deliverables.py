"""Validate artifact links and source hashes, then package the local deliverables."""
from pathlib import Path
import ast
import hashlib
import json
import os
import re
import zipfile
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[1]


if __name__ == '__main__':
    manifest = json.loads((ROOT / 'validation' / 'source_manifest.json').read_text())
    for relative, expected in manifest.items():
        actual = hashlib.sha256((ROOT / relative).read_bytes()).hexdigest()
        assert actual == expected['sha256'], f'Source changed: {relative}'
    docs = ['README.md', 'results_discussion.md', 'appendix_seventh_order.md', 'analysis_methods.md']
    link_count = 0
    for name in docs:
        text = (ROOT / name).read_text(encoding='utf-8')
        for target in re.findall(r'\[[^\]]*\]\(([^)]+)\)', text):
            if target.startswith(('https://', 'http://', '#')):
                continue
            assert (ROOT / target.split('#')[0]).exists(), f'Broken link in {name}: {target}'
            link_count += 1
    scripts = list((ROOT / 'code').glob('*.py'))
    for path in scripts:
        ast.parse(path.read_text(encoding='utf-8'), filename=str(path))
    assert len(list((ROOT / 'figures').glob('*.png'))) == 7
    assert len(list((ROOT / 'figures').glob('*.svg'))) == 7
    reader = (ROOT / 'index.html').read_text(encoding='utf-8')
    assert reader.count('src="data:image/png;base64,') == 7
    assert 'MATHPLACEHOLDER' not in reader
    assert '42 passed' in (ROOT / 'validation' / 'tests.log').read_text(encoding='utf-16' if (ROOT / 'validation' / 'tests.log').read_bytes().startswith(b'\xff\xfe') else 'utf-8-sig')
    revision = json.loads((ROOT / 'validation' / 'revision_checks.json').read_text(encoding='utf-8'))
    assert revision['scientific_files_unchanged'], 'Scientific inputs changed during the prose revision'
    assert revision['reader_matches_current_documents'], 'Reader is stale'
    for relative, expected_hash in {**revision['document_sha256'], **revision['scientific_sha256']}.items():
        assert hashlib.sha256((ROOT / relative).read_bytes()).hexdigest() == expected_hash, f'Revision checks are stale: {relative}'
    assert hashlib.sha256((ROOT / 'index.html').read_bytes()).hexdigest() == revision['reader_sha256'], 'Reader checks are stale'
    assert revision['reader_visual_checks_passed'], 'Reader visual checks did not pass'
    report = dict(checked_at_utc=datetime.now(timezone.utc).isoformat(),
                  source_hashes_verified=len(manifest), local_document_links_verified=link_count,
                  python_files_parsed=len(scripts), png_figures=7, svg_figures=7,
                  embedded_reader_figures=7, archived_tests_passed=42,
                  scientific_files_unchanged=True, reader_matches_current_documents=True)
    (ROOT / 'validation' / 'package_checks.json').write_text(json.dumps(report, indent=2), encoding='utf-8')
    archive = ROOT.parent / 'bryan_diagnostics_results.zip'
    ignored = {'__pycache__', '.pytest_cache', 'previews'}
    # Ship the current contribution and its evidence, excluding historical audits,
    # backup drafts and retrieved website shells from the class handoff.
    packaged = [ROOT / name for name in docs + ['index.html', 'requirements.txt']]
    for folder in ['code', 'data', 'figures', 'sources', 'validation']:
        for directory, subdirs, filenames in os.walk(ROOT / folder):
            subdirs[:] = sorted(d for d in subdirs if d not in ignored)
            packaged.extend(Path(directory) / name for name in sorted(filenames))
    with zipfile.ZipFile(archive, 'w', compression=zipfile.ZIP_DEFLATED) as bundle:
        for path in sorted(packaged):
            bundle.write(path, Path(ROOT.name) / path.relative_to(ROOT))
    with zipfile.ZipFile(archive) as bundle:
        assert bundle.testzip() is None
        report['archive_files'] = len(bundle.namelist())
    report['archive_bytes'] = archive.stat().st_size
    print(json.dumps(report, indent=2))
    print(archive)
