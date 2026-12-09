"""Local review service: queue source mask requests and refresh real Python fits."""
from concurrent.futures import ThreadPoolExecutor
from functools import partial
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
import json
import math
import subprocess
import sys
import threading
import uuid
from .html_review import review_data, write_html_review


class ReviewService:
    def __init__(self, output, runner=subprocess.run):
        self.output = Path(output).resolve()
        self.runner = runner
        self.pool = ThreadPoolExecutor(max_workers=1)
        self.jobs = {}
        self.lock = threading.Lock()

    def submit(self, request):
        state = review_data(self.output)
        source = next((s for s in state['sources'] if s['id'] == request.get('source')), None)
        if request.get('dataset') != state['dataset'] or not source or source['status'] != 'ok':
            raise ValueError('Request must identify an assessed source in this sample')
        mask = request.get('mask', {})
        lo, hi, reason = mask.get('lo'), mask.get('hi'), mask.get('reason')
        if (type(lo) not in (float, int) or type(hi) not in (float, int)
                or not math.isfinite(lo) or not math.isfinite(hi) or not 0 < lo < hi <= 5.3
                or not isinstance(reason, str) or not reason.strip()):
            raise ValueError('Require 0 < start < end <= 5.3 microns and a reason')
        notes = request.get('notes', '')
        if not isinstance(notes, str):
            raise ValueError('Notes must be text')
        job_id = uuid.uuid4().hex
        with self.lock:
            self.jobs[job_id] = dict(status='queued', source=source['id'])
        self.pool.submit(self.run, job_id, state['dataset'], source['id'], mask, notes)
        return job_id

    def run(self, job_id, dataset, source, mask, notes):
        folder = self.output / 'live_refits' / job_id
        folder.mkdir(parents=True)
        decisions = dict(schema_version=1, dataset=dataset, decisions={source: dict(
            status='mask requested', notes=notes, masks=[mask])})
        request_path = folder / 'request.json'
        request_path.write_text(json.dumps(decisions, indent=2) + '\n')
        with self.lock:
            self.jobs[job_id]['status'] = 'running'
        try:
            script = Path(__file__).resolve().parents[4] / 'scripts/experimental/source_analysis/apply_fs_review_masks.py'
            with (folder / 'refit.log').open('w') as log:
                result = self.runner([sys.executable, str(script), str(request_path), '--output', str(self.output)],
                                     stdout=log, stderr=subprocess.STDOUT, check=False)
            if result.returncode:
                raise RuntimeError(f'Refit failed; see {folder / "refit.log"}')
            state = review_data(self.output)
            updated = next(s for s in state['sources'] if s['id'] == source)
            with self.lock:
                self.jobs[job_id].update(status='complete', result=updated)
        except Exception as exc:
            with self.lock:
                self.jobs[job_id].update(status='failed', error=str(exc))


class ReviewHandler(SimpleHTTPRequestHandler):
    def __init__(self, *args, service, **kwargs):
        self.service = service
        super().__init__(*args, directory=str(service.output), **kwargs)

    def end_headers(self):
        self.send_header('Cache-Control', 'no-store')
        super().end_headers()

    def send_json(self, status, value):
        body = json.dumps(value).encode()
        self.send_response(status)
        self.send_header('Content-Type', 'application/json')
        self.send_header('Content-Length', str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def do_GET(self):
        if self.path == '/api/state':
            return self.send_json(200, review_data(self.service.output))
        if self.path.startswith('/api/jobs/'):
            job = self.path.removeprefix('/api/jobs/')
            with self.service.lock:
                state = dict(self.service.jobs.get(job, dict(status='missing')))
            return self.send_json(404 if state['status'] == 'missing' else 200, state)
        if self.path == '/':
            self.path = '/REVIEW.html'
        super().do_GET()

    def do_POST(self):
        # Only the same-origin page served by this loopback service may mutate fits.
        expected = f'127.0.0.1:{self.server.server_port}'
        if (self.headers.get('Host') != expected
                or self.headers.get('Origin') != f'http://{expected}'):
            return self.send_json(403, dict(error='Use the review page served by this local service'))
        if self.path != '/api/masks':
            return self.send_json(404, dict(error='Unknown endpoint'))
        try:
            size = int(self.headers.get('Content-Length', '0'))
            if not 0 < size <= 16384:
                raise ValueError('Invalid request size')
            request = json.loads(self.rfile.read(size))
            job = self.service.submit(request)
        except (ValueError, TypeError, KeyError) as exc:
            return self.send_json(400, dict(error=str(exc)))
        self.send_json(202, dict(job=job))


def serve(output, port=8765):
    write_html_review(output)
    service = ReviewService(output)
    try:
        with ThreadingHTTPServer(('127.0.0.1', port), partial(ReviewHandler, service=service)) as server:
            print(f'Live source review: http://127.0.0.1:{server.server_port}/REVIEW.html', flush=True)
            server.serve_forever()
    finally:
        service.pool.shutdown(wait=True)
