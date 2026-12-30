"""Exercise actual built pages in a private temporary copy. Run python3 -IB test_semantic.py."""
import json
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parent))
from semantic import ROOT, audit


class SemanticTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        work = tempfile.TemporaryDirectory()
        cls.addClassCleanup(work.cleanup)
        cls.root = Path(work.name)
        for pattern in ('**/index.html', 'data/*.json'):
            for path in ROOT.glob(pattern):
                target = cls.root/path.relative_to(ROOT)
                target.parent.mkdir(parents=True,exist_ok=True)
                shutil.copyfile(path,target)
        cls.graph = audit(cls.root)

    def reject(self, name, before, after):
        path = self.root/name
        old = path.read_text()
        self.assertIn(before,old)
        try:
            path.write_text(old.replace(before,after,1))
            with self.assertRaises(ValueError):
                audit(self.root)
        finally:
            path.write_text(old)

    def test_version(self):
        pdf = next(iter(self.graph['papers'].values()))['current']
        self.reject('papers/index.html',pdf,pdf.replace('/research/','/old/research/'))

    def test_locale(self):
        self.reject('ru/three-body/index.html','<html lang="ru"','<html lang="en"')

    def test_target(self):
        self.reject('three-body/index.html','id="q3"','id="bad-q3"')

    def test_backlink(self):
        key,card = next(iter(self.graph['papers'].items()))
        page = (self.root/'papers/index.html').read_text()
        fragment = page.split('id="'+card['id'].split('#')[-1]+'"',1)[1].split('</article>',1)[0]
        target = card['returns'][0]
        self.assertIn(target,fragment)
        self.reject('papers/index.html',fragment,fragment.replace(target,'about/'))

    def test_orphan(self):
        path = self.root/'data/reading.json'
        current = json.loads(path.read_bytes())
        next(keys for keys in current.values() if keys).pop()
        self.reject('data/reading.json',path.read_text(),json.dumps(current))


if __name__=='__main__':
    unittest.main()
