import importlib.util
from pathlib import Path
import tempfile
import unittest

SPEC = importlib.util.spec_from_file_location('sync_index', Path(__file__).with_name('sync_index.py'))
module = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(module)


class SyncTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        (self.root / 'threads').mkdir()
        self.index = self.root / 'THREADS.md'
        self.index.write_text('User notes\n' + module.START + '\n\n' + module.END + '\nStage definitions\n')

    def thread(self, filename='one.md', status='Active'):
        path = self.root / 'threads' / filename
        path.write_text(f'# A thread\n\n**Scientific stage:** Exploratory\n**Implementation stage:** Structured\n**Work status:** {status}\n')
        return path

    def test_update_preserves_notes_and_is_idempotent(self):
        path = self.thread()
        self.assertTrue(module.sync(self.root))
        self.assertFalse(module.sync(self.root))
        path.write_text(path.read_text().replace('Active', 'Parked'))
        self.assertTrue(module.sync(self.root))
        text = self.index.read_text()
        self.assertTrue(text.startswith('User notes\n'))
        self.assertTrue(text.endswith('\nStage definitions\n'))
        self.assertIn('background-color: #fef3c7;', text)
        self.assertIn('>Parked</td>', text)
        self.assertNotIn('🟡', text)

    def test_html_escapes_titles_and_preserves_order(self):
        path = self.thread('z.md')
        path.write_text(path.read_text().replace('# A thread', '# A <tag> & title'))
        module.sync(self.root)
        self.thread('a.md')
        module.sync(self.root)
        text = self.index.read_text()
        self.assertIn('A &lt;tag&gt; &amp; title', text)
        self.assertLess(text.index('threads/z.md'), text.index('threads/a.md'))
        self.assertFalse(module.sync(self.root))

    def test_invalid_or_duplicate_field_leaves_index_untouched(self):
        path = self.thread(status='[choose]')
        original = self.index.read_bytes()
        with self.assertRaises(ValueError):
            module.sync(self.root)
        self.assertEqual(original, self.index.read_bytes())
        self.thread()
        path.write_text(path.read_text() + '**Work status:** Closed\n')
        with self.assertRaises(ValueError):
            module.sync(self.root)
        self.assertEqual(original, self.index.read_bytes())

    def test_discovery_removal_template_exclusion_and_check_mode(self):
        path = self.thread('new thread.md')
        (self.root / 'threads/TEMPLATE.md').write_text('Unfilled template')
        original = self.index.read_bytes()
        self.assertTrue(module.sync(self.root, check=True))
        self.assertEqual(original, self.index.read_bytes())
        module.sync(self.root)
        self.assertIn('threads/new%20thread.md', self.index.read_text())
        path.unlink()
        module.sync(self.root)
        self.assertNotIn('threads/new%20thread.md', self.index.read_text())

    def test_missing_markers_does_not_overwrite(self):
        self.index.write_text('Handwritten index')
        with self.assertRaises(ValueError):
            module.sync(self.root)
        self.assertEqual(self.index.read_text(), 'Handwritten index')


if __name__ == '__main__':
    unittest.main()
