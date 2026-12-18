"""Release interface and file-safety regression tests."""
from pathlib import Path
import importlib.util
import subprocess
import sys
import tempfile
import unittest
import hashlib
from unittest.mock import patch

ROOT = Path(__file__).resolve().parent.parent

class PackageSafetyTests(unittest.TestCase):
    def test_package_importable(self):
        self.assertIsNotNone(importlib.util.find_spec('dptr'))

    def test_output_policy(self):
        from dptr.paths import prepare_output
        with tempfile.TemporaryDirectory(prefix='dptr test ') as tmp:
            output=Path(tmp)/'fresh result'
            self.assertEqual(prepare_output(output), output.resolve())
            self.assertTrue(output.is_dir())
            with self.assertRaises(FileExistsError):
                prepare_output(output)
        with self.assertRaises(ValueError):
            prepare_output(ROOT/'data'/'never_write_test')
        self.assertFalse((ROOT/'data'/'never_write_test').exists())

    def test_unknown_task_nonzero(self):
        p=subprocess.run([sys.executable,'-B','-m','dptr','reproduce','--task','unknown','--output-dir','unused'],cwd=ROOT,capture_output=True)
        self.assertNotEqual(p.returncode,0)
        self.assertFalse((ROOT/'unused').exists())

    def test_existing_output_refused(self):
        with tempfile.TemporaryDirectory(prefix='dptr test ') as tmp:
            p=subprocess.run([sys.executable,'-B','-m','dptr','reproduce','--task','algebra','--output-dir',tmp],cwd=ROOT,capture_output=True)
            self.assertNotEqual(p.returncode,0)
            self.assertEqual(list(Path(tmp).iterdir()),[])

    def test_release_missing_and_corrupt_file_fail(self):
        from dptr import validation, __version__
        with tempfile.TemporaryDirectory(prefix='dptr integrity ') as tmp:
            root=Path(tmp).resolve()
            (root/'VERSION').write_text(__version__+'\n',encoding='utf-8')
            (root/'sample.json').write_text('{"exact":"1/3"}',encoding='utf-8')
            def manifest():
                lines=[hashlib.sha256((root/p).read_bytes()).hexdigest()+'  '+p for p in ['VERSION','sample.json']]
                (root/'SHA256SUMS.txt').write_text('\n'.join(lines)+'\n',encoding='utf-8')
            manifest()
            with patch.object(validation,'PACKAGE_ROOT',root):
                self.assertEqual(len(validation.check_integrity()),2)
                (root/'sample.json').write_text('{"exact":"1/2"}',encoding='utf-8')
                with self.assertRaises(ValueError): validation.check_integrity()
                manifest()
                (root/'sample.json').unlink()
                with self.assertRaises(ValueError): validation.check_integrity()

    def test_imports_have_no_writes(self):
        code='''import sys,os,importlib,pkgutil
def audit(event,args):
    if event=='open':
        mode=args[1];flags=args[2]
        if (isinstance(mode,str) and any(x in mode for x in 'wax+')) or (isinstance(flags,int) and flags & (os.O_WRONLY|os.O_RDWR|os.O_CREAT|os.O_TRUNC)):
            raise RuntimeError('import attempted write')
    if event in ('os.mkdir','os.remove','os.rename','os.rmdir'):
        raise RuntimeError('import attempted filesystem mutation')
sys.addaudithook(audit)
import dptr
for m in pkgutil.iter_modules(dptr.__path__): importlib.import_module('dptr.'+m.name)
'''
        p=subprocess.run([sys.executable,'-B','-c',code],cwd=ROOT,capture_output=True,text=True)
        self.assertEqual(p.returncode,0,p.stderr)

    def test_check_from_unrelated_directory(self):
        with tempfile.TemporaryDirectory(prefix='dptr unrelated path ') as tmp:
            p=subprocess.run([sys.executable,'-B',str(ROOT/'check.py'),'--check'],cwd=tmp,capture_output=True,text=True)
            self.assertEqual(p.returncode,0,p.stderr)
            self.assertIn('"release_unchanged": true',p.stdout)

if __name__=='__main__':
    unittest.main()
