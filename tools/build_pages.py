"""Build a bounded Pages site while retaining large immutable resources in Git.

No source resources are deleted. Large binary downloads/field arrays are served
from their original public repository paths pinned to the deployment commit.
"""
from pathlib import Path
import argparse, json, os, re, shutil, urllib.parse

THRESHOLD = 1_000_000
MAX_SITE_BYTES = 900_000_000
LARGE_EXTENSIONS = {'.gz', '.pt', '.npz', '.zip', '.bin', '.ply'}
# Keep research data in Git and serve it through the immutable resource router.
PROJECT_DATA_EXTENSIONS = {
    '.json', '.jsonl', '.csv', '.tsv', '.txt', '.log', '.dat',
    '.npy', '.npz', '.pt', '.pth', '.ckpt', '.onnx', '.bin', '.u8', '.f32', '.f64',
    '.h5', '.hdf5', '.parquet', '.arrow', '.feather', '.xlsx', '.xls', '.mat',
    '.vtk', '.vtu', '.vtp', '.vti', '.pvd', '.xmf', '.xdmf', '.nrrd',
    '.ply', '.stl', '.obj', '.msh', '.mesh', '.fe', '.brep', '.inp', '.sha256',
    '.zip', '.gz', '.tgz', '.tar', '.7z', '.rar',
}

ROUTER = r'''(() => {
  'use strict';
  const external = __RESOURCE_MAP__;
  function route(input) {
    try {
      const url = new URL(String(input), document.baseURI);
      if (url.origin !== location.origin) return String(input);
      const path = decodeURIComponent(url.pathname).replace(/^\//, '');
      return external[path] || String(input);
    } catch (_) { return String(input); }
  }
  const nativeFetch = window.fetch;
  window.fetch = function(input, init) {
    const request = input instanceof Request;
    const oldUrl = request ? input.url : String(input);
    const target = route(oldUrl);
    if (target === oldUrl) return nativeFetch.call(this, input, init);
    const options = Object.assign({}, init, {mode:'cors', credentials:'omit'});
    const headers = new Headers(options.headers || (request ? input.headers : undefined));
    headers.delete('Authorization'); headers.delete('Cookie'); options.headers = headers;
    return nativeFetch.call(this, request ? new Request(target, input) : target, options);
  };
  const nativeOpen = XMLHttpRequest.prototype.open;
  XMLHttpRequest.prototype.open = function(method, url, ...rest) {
    return nativeOpen.call(this, method, route(url), ...rest);
  };
  function rewriteLinks(root) {
    const images = root.querySelectorAll ? Array.from(root.querySelectorAll('img[src]')) : [];
    if (root.matches && root.matches('img[src]')) images.push(root);
    for (const image of images) {
      const old = image.getAttribute('src'), target = route(old);
      if (target !== old) image.setAttribute('src', target);
    }

    const links = root.querySelectorAll ? root.querySelectorAll('a[href]') : [];
    for (const anchor of links) {
      const target = route(anchor.getAttribute('href'));
      if (target !== anchor.getAttribute('href')) anchor.setAttribute('href', target);
    }
    if (root.matches && root.matches('a[href]')) {
      const target = route(root.getAttribute('href'));
      if (target !== root.getAttribute('href')) root.setAttribute('href', target);
    }
  }
  function start() {
    rewriteLinks(document);
    new MutationObserver(records => {
      for (const record of records) {
        if (record.type === 'attributes') rewriteLinks(record.target);
        else for (const node of record.addedNodes) if (node.nodeType === 1) rewriteLinks(node);
      }
    }).observe(document.documentElement, {subtree:true, childList:true, attributes:true, attributeFilter:['href','src']});
  }
  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', start, {once:true});
  else start();
})();
'''

def build(source, output, repository, commit):
    source, output = Path(source).resolve(), Path(output).resolve()
    if source == output or source in output.parents:
        raise ValueError('Output must be outside source to prevent recursive packaging')
    if output.exists():
        raise ValueError('Use a new output directory; do not delete or overwrite unrelated files')
    if not re.fullmatch(r'[0-9a-f]{40}', commit):
        raise ValueError('A full immutable source commit is required')
    output.mkdir(parents=True)
    resources, copied, total_source = {}, [], 0
    data_file_count, data_file_bytes, data_projects = 0, 0, {}
    for path in sorted(source.rglob('*')):
        relative = path.relative_to(source)
        if any(part in {'.git', '.github', '__pycache__'} for part in relative.parts):
            continue
        if path.is_symlink():
            raise ValueError('Pages artifact must not contain symlinks: ' + str(relative))
        if not path.is_file():
            continue
        size = path.stat().st_size
        total_source += size
        name = relative.as_posix()
        project_data = path.suffix.lower() in PROJECT_DATA_EXTENSIONS and name != 'robots.txt'
        if project_data:
            data_file_count += 1
            data_file_bytes += size
            project = relative.parts[0] if len(relative.parts) > 1 else '(root)'
            stats = data_projects.setdefault(project, dict(files=0, bytes=0))
            stats['files'] += 1
            stats['bytes'] += size
        resolved_report_resource = name.startswith(('PLIC-VOF/resolved-plic/assets/', 'PLIC-VOF/resolved-plic/downloads/', 'PLIC-VOF/network-size/assets/', 'PLIC-VOF/network-size/downloads/', 'PLIC-VOF/network-size/models/', 'PLIC-VOF/failure-cases/assets/', 'PLIC-VOF/failure-cases/downloads/', 'PLIC-VOF/curvature-10m/assets/', 'PLIC-VOF/curvature-10m/downloads/', 'PLIC-VOF/curvature-10m/models/'))
        # Archive chunks must remain bounded individually for scientific Git
        # provenance; many sub-MB chunks can still exhaust Pages together.
        # Route ALL ZIPs by the same immutable, byte-preserving mechanism.
        # This report retains many small scientific assets. Keep its HTML in
        # Pages and serve its original data/figures immutably, without relaxing
        # the shared site's size guard or changing unrelated project resources.
        physical_report_asset = name.startswith(('VariDrainage/edge-physics/', 'VariDrainage/retained-five/', 'VariDrainage/method-review/', 'VariDrainage/froth/report/process-20261120/', 'VariDrainage/froth/report/native-topology-20261120/', 'VariDrainage/spatial-diagnosis-20261120/')) and path.suffix.lower() != '.html'
        # Scientific JSON ledgers are original downloadable datasets, too.
        # Reuse the existing anchor/fetch/XHR router and retain byte-exact Git
        # originals rather than letting adjacent reports exhaust the site.
        scientific_ledger = name.startswith('VariDrainage/') and path.suffix.lower() == '.json' and size >= 100_000
        # Keep the latest reference report and its inline PNGs in Pages. Its
        # downloadable evidence (sources, logs, audit ledgers and vector PDFs)
        # uses the same commit-pinned router, preserving all original bytes.
        reference_download = name.startswith(('VariDrainage/retained-reference/', 'VariDrainage/retained-five/')) and path.suffix.lower() not in {'.html', '.png'}
        plate_report_asset = name.startswith(('GeoBC-show/assets/plate-p06-v1/', 'GeoBC-show/assets/plate-p07-v1/', 'GeoBC-show/assets/plate-p08-v1/')) and path.suffix.lower() in {'.png', '.json', '.csv', '.u8'}
        plate_p08_vector = name.startswith('GeoBC-show/assets/plate-p08-v1/') and path.suffix.lower() == '.svg'
        p09_science_asset = name.startswith('GeoBC-show/assets/plate-p09-v1/') and path.suffix.lower() not in {'.js', '.css', '.html'}
        p10_science_asset = name.startswith('GeoBC-show/assets/plate-p10-v1/') and path.suffix.lower() not in {'.js', '.css', '.html'}
        vof_film_media = name.startswith('vof-lagrangian-films/') and path.suffix.lower() in {'.png', '.mp4', '.pdf'}
        harness_download = name.startswith('project/agent-climate/harness/data/') or name == 'project/agent-climate/harness/benchmark-results.xlsx'
        operator_report_asset = name.startswith('PLIC-VOF/operator-ablation/') and path.suffix.lower() not in {'.html', '.js', '.css'}
        plic_plot_asset = name.startswith(('PLIC-VOF/assets/', 'PLIC-VOF/supplement-20261105/figures/')) and path.suffix.lower() == '.png'
        operator_single_html = name == 'PLIC-VOF/operator-ablation/wide-native/downloads/NeuralVOF-results-offline-readable.html' or name.startswith(('PLIC-VOF/resolved-plic/downloads/', 'vof-lagrangian-films/2026-12-22-coupled-raft/downloads/', 'vof-lagrangian-films/2026-12-24-foam-morphology/downloads/', 'vof-lagrangian-films/2026-12-24-foam-drainage-rupture/downloads/', 'vof-lagrangian-films/2026-12-24-cup60-rising-nonmanifold-foam/downloads/'))
        lug_benchmark_asset = name.startswith('GeoBC-show/assets/lug-benchmark-v1/') and path.suffix.lower() not in {'.html', '.js', '.css'}
        if project_data or resolved_report_resource or lug_benchmark_asset or operator_single_html or plic_plot_asset or operator_report_asset or p10_science_asset or p09_science_asset or vof_film_media or harness_download or plate_report_asset or plate_p08_vector or physical_report_asset or scientific_ledger or reference_download or path.suffix.lower() == '.zip' or (size >= THRESHOLD and path.suffix.lower() in LARGE_EXTENSIONS):
            resources[name] = ('https://raw.githubusercontent.com/' + repository + '/' + commit + '/' + urllib.parse.quote(name, safe='/'))
            continue
        target = output / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(path, target)
        copied.append(target)
    tag = '<script src="/pages-resource-router.js?v=' + commit[:12] + '"></script>'
    html_count = 0
    for path in copied:
        if path.suffix.lower() != '.html':
            continue
        raw = path.read_bytes()
        text = raw.decode('utf-8')
        # Rewrite only image sources that match the explicit immutable map.
        # The new five-micron figures also appear on the root/summary pages.
        import posixpath
        parent = path.relative_to(output).parent.as_posix()
        def media_resource(match):
            src = match.group(2)
            name = src.lstrip('/') if src.startswith('/') else posixpath.normpath(posixpath.join(parent, src))
            return match.group(1) + resources.get(name, src) + match.group(3)
        text = re.sub(r'(<img\b[^>]*\bsrc=["\x27])([^"\x27]+)(["\x27])', media_resource, text, flags=re.I)
        if parent == 'vof-lagrangian-films' or parent.startswith('vof-lagrangian-films/') or parent == 'VariDrainage/froth/report':
            def route_video(match):
                return re.sub(r'(\s(?:src|poster)=["\x27])([^"\x27]+)(["\x27])', media_resource, match.group(), flags=re.I)
            text = re.sub(r'<video\b[^>]*>', route_video, text, flags=re.I)
        # Preserve exact source bytes apart from this routing tag.
        if re.search(r'<head\b[^>]*>', text, flags=re.I):
            text = re.sub(r'(<head\b[^>]*>)', lambda m: m.group(1) + tag, text, count=1, flags=re.I)
        else:
            text = tag + text
        path.write_bytes(text.encode('utf-8'))
        html_count += 1
    router = ROUTER.replace('__RESOURCE_MAP__', json.dumps(resources, ensure_ascii=True, separators=(',', ':')))
    (output / 'pages-resource-router.js').write_bytes(router.encode('utf-8'))
    (output / '.nojekyll').write_bytes(b'')
    report = dict(source_commit=commit, repository=repository, source_bytes=total_source,
                  external_resource_count=len(resources), html_pages=html_count,
                  resource_policy='Public original files remain in Git; immutable raw URLs; no numerical changes',
                  project_data_files_outside_pages=data_file_count,
                  project_data_source_bytes=data_file_bytes,
                  project_data_by_directory=data_projects,
                  max_site_bytes=MAX_SITE_BYTES)
    report['site_bytes_before_report'] = sum(p.stat().st_size for p in output.rglob('*') if p.is_file())
    (output / 'pages-build-report.json').write_text(json.dumps(report, indent=2)+'\n', encoding='utf-8')
    total = sum(p.stat().st_size for p in output.rglob('*') if p.is_file())
    if total >= MAX_SITE_BYTES:
        raise ValueError(f'Pages payload {total:,} bytes exceeds {MAX_SITE_BYTES:,}-byte safety budget')
    print(json.dumps({**report, 'site_bytes':total}, indent=2))
    return report

if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--source', required=True)
    parser.add_argument('--output', required=True)
    parser.add_argument('--repository', required=True)
    parser.add_argument('--commit', required=True)
    args = parser.parse_args()
    build(args.source, args.output, args.repository, args.commit)
