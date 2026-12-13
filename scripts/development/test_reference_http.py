#!/usr/bin/env python3
"""Loopback checks for the public reference HTTP acquisition used by R and Python."""
import gzip
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import importlib.util
import os
from pathlib import Path
import socket
import subprocess
import tempfile
from threading import Thread
import unittest

SOURCE = Path(__file__).resolve().parents[1] / 'data/download_public_data.py'
SPEC = importlib.util.spec_from_file_location('download_public_data', SOURCE)
download = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(download)
FASTA = gzip.compress(b'>synthetic\nTACGGTAA\n', mtime=0)
OTHER = gzip.compress(b'>sibling\nGCTAGACA\n', mtime=0)
CUT = 12


class ReferenceHTTP(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.requests = []
        self.mode = 'valid'
        self.interrupt = True
        fixture = self

        class Server(BaseHTTPRequestHandler):
            def do_GET(self):
                if self.path == '/redirect':
                    self.send_response(307)
                    self.send_header('Location', '/source')
                    self.end_headers()
                    return
                range_ = self.headers.get('Range')
                fixture.requests.append((range_, self.headers.get('If-Range')))
                mode = fixture.mode
                status, body, size, tag = 200, FASTA, len(FASTA), '"fixed"'
                content_range = None
                if mode == 'weak':
                    tag = 'W/"fixed"'
                if mode == 'gzip-invalid':
                    body, size = FASTA[:-3], len(FASTA) - 3
                if mode == 'changed' and (range_ or len(fixture.requests) > 1):
                    body, size, tag = OTHER, len(OTHER), '"changed"'
                if range_ and mode == 'unsatisfiable':
                    self.send_response(416)
                    self.end_headers()
                    return
                if range_ and mode not in ('ignore', 'changed'):
                    pos = int(range_.removeprefix('bytes=').rstrip('-'))
                    total = len(FASTA)
                    status, size, body = 206, total - pos, FASTA[pos:]
                    if mode == 'unmatched-etag':
                        tag = '"incorrect"'
                    if mode == 'wrong-length':
                        size += 1
                    if mode == 'wrong-offset':
                        pos += 1
                    content_range = f'bytes {pos}-{total - 1}/{total}'
                    if mode == 'short-tail':
                        body = body[:2]
                elif fixture.interrupt:
                    fixture.interrupt = False
                    body = body[:CUT]
                self.send_response(status)
                self.send_header('ETag', tag)
                self.send_header('Content-Length', str(size))
                if content_range is not None:
                    self.send_header('Content-Range', content_range)
                self.end_headers()
                self.wfile.write(body)
                self.wfile.flush()
                if len(body) != size:
                    self.connection.shutdown(socket.SHUT_WR)

            def log_message(self, *args):
                pass

        server = ThreadingHTTPServer(('127.0.0.1', 0), Server)
        thread = Thread(target=server.serve_forever, kwargs={'poll_interval': .01}, daemon=True)
        thread.start()
        self.addCleanup(server.server_close)
        self.addCleanup(thread.join, 3)
        self.addCleanup(server.shutdown)
        self.url = f'http://127.0.0.1:{server.server_port}/redirect'
        self.target = self.root / 'test.fa.gz'

    def test_verified_resume_after_redirect(self):
        download.acquire(self.url, self.target)
        self.assertEqual(self.target.read_bytes(), FASTA)
        self.assertEqual(self.requests, [(None, None), ('bytes=12-', '"fixed"')])

    def test_r_backend_entrypoint(self):
        script = os.environ.get('NEO_TEST_HTTP_INSTALLED', str(SOURCE))
        if os.environ.get('NEO_TEST_R_HTTP') == '1':
            args = ['Rscript', '--vanilla', '-e',
                    'args <- commandArgs(TRUE); Neoantimon2:::setup_download_file(args[1L], args[2L])',
                    self.url, str(self.target)]
        else:
            args = [os.sys.executable, script, '--http-stage', self.url,
                    '--http-state', str(self.root / 'state'), '--output', str(self.target)]
        result = subprocess.run(args, capture_output=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.target.read_bytes(), FASTA)
        self.assertEqual(len(self.requests), 2)

    def test_200_ignored_range_and_changed_validator(self):
        for mode, expected in [('ignore', FASTA), ('changed', OTHER)]:
            with self.subTest(mode=mode):
                self.target.unlink(missing_ok=True)
                self.interrupt, self.requests, self.mode = True, [], mode
                download.acquire(self.url, self.target)
                self.assertEqual(self.target.read_bytes(), expected)
                self.assertEqual(len(self.requests), 2)

    def test_weak_etag_is_never_used(self):
        self.mode = 'weak'
        download.acquire(self.url, self.target)
        self.assertEqual(self.requests, [(None, None), (None, None)])

    def test_invalid_ranges_restart_from_zero(self):
        for mode in ['unsatisfiable', 'wrong-length', 'wrong-offset', 'unmatched-etag']:
            with self.subTest(mode=mode):
                self.target.unlink(missing_ok=True)
                self.interrupt, self.requests, self.mode = True, [], mode
                download.acquire(self.url, self.target)
                self.assertEqual(self.target.read_bytes(), FASTA)
                self.assertEqual(self.requests[-1], (None, None))
                self.assertEqual(len(self.requests), 3)

    def test_incomplete_206_keeps_verified_prefix_for_later_process(self):
        self.mode = 'short-tail'
        with self.assertRaisesRegex(RuntimeError, 'incomplete'):
            download.acquire(self.url, self.target)
        self.assertFalse(self.target.exists())
        partial, = (self.root / '.neo-download-state').glob('*.part')
        self.assertEqual(partial.read_bytes(), FASTA[:CUT])
        self.mode = 'valid'
        download.acquire(self.url, self.target)
        self.assertEqual(self.target.read_bytes(), FASTA)

    def test_bad_gzip_and_digest_do_not_promote(self):
        self.interrupt, self.mode = False, 'gzip-invalid'
        with self.assertRaises(subprocess.CalledProcessError):
            download.acquire(self.url, self.target)
        self.assertFalse(self.target.exists())
        self.mode = 'valid'

        def reject(path):
            download.validate(path, 'fasta')
            download.check_sha256(path, '0' * 64)

        with self.assertRaisesRegex(ValueError, 'SHA256'):
            download.acquire(self.url, self.target, validator=reject)
        self.assertFalse(self.target.exists())

    def test_two_writers_each_get_verified_bytes(self):
        cmd = [os.sys.executable, str(SOURCE), '--http-stage', self.url,
               '--http-state', str(self.root / 'state'), '--output']
        targets = [self.root / 'first', self.root / 'second']
        jobs = [subprocess.Popen(cmd + [str(target)], stderr=subprocess.PIPE) for target in targets]
        for job in jobs:
            _, errors = job.communicate(timeout=10)
            self.assertEqual(job.returncode, 0, errors)
        self.assertEqual([target.read_bytes() for target in targets], [FASTA, FASTA])
        self.assertEqual(self.requests, [(None, None), ('bytes=12-', '"fixed"'), (None, None)])


if __name__ == '__main__':
    unittest.main(verbosity=2)
