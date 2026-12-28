"""Keep the case catalog usable without optional solver dependencies."""
import json
from pathlib import Path
import re

import yaml

root = Path(__file__).resolve().parents[2]
cases = root/'cases'


def test_inputs():
    configs = list(cases.rglob('case.yaml'))
    assert configs
    for config in configs:
        fields = yaml.safe_load(config.read_text())
        assert (config.parent/fields['mesh']).is_file(), config
        assert any((path/'README.md').is_file() for path in
                   (config.parent, config.parent.parent)), config


def test_document_links():
    for doc in [root/'README.md', root/'PROGRESS.md', *(root/'docs').rglob('*.md'), *cases.rglob('*.md')]:
        for url in re.findall(r'\]\(([^)]+)\)', doc.read_text()):
            if not url.startswith(('http:', 'https:', '#')):
                assert (doc.parent/url.split('#')[0]).exists(), (doc, url)


def test_evidence_paths():
    for task in json.loads((root/'tasks.json').read_text())['tasks']:
        paths = [check['artifact'] for check in task.get('checks', []) if 'artifact' in check]
        for name in paths + task.get('reports', []):
            if name.startswith('cases/'):
                assert (root/name).is_file(), name
