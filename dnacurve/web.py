#!/usr/bin/env python3
# dnacurve/web.py

# Copyright (c) 2005-2027, Christoph Gohlke
# All rights reserved.
#
# Redistribution and use in source and binary forms, with or without
# modification, are permitted provided that the following conditions are met:
#
# 1. Redistributions of source code must retain the above copyright notice,
#    this list of conditions and the following disclaimer.
#
# 2. Redistributions in binary form must reproduce the above copyright notice,
#    this list of conditions and the following disclaimer in the documentation
#    and/or other materials provided with the distribution.
#
# 3. Neither the name of the copyright holder nor the names of its
#    contributors may be used to endorse or promote products derived from
#    this software without specific prior written permission.
#
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
# AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
# IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
# ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
# LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
# CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
# SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
# INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
# CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
# ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
# POSSIBILITY OF SUCH DAMAGE.

# Any code or documentation derived from this source or its documentation,
# including ports, translations, and reimplementations, whether produced by
# humans or AI, MUST retain the above copyright notice and the license text.

"""DNA Curvature Analysis web application.

Run the web application in a local web server::

    python -m dnacurve.web

The application is run in a local server based on the http.server module,
and a web browser is opened.

Set the maximum sequence length with the ``DNACURVE_MAXLEN`` environment
variable.

Do not run the built-in server in a production deployment.
Instead, for example, create a Flask app and serve it on a production server::

    # app.py
    from dnacurve.web import response
    from flask import Flask, request
    app = Flask(__name__)
    @app.route('/', methods=['GET', 'POST'])
    def root():
        return response(request.form, request.base_url)

"""

from __future__ import annotations

__all__ = ['HELP', 'main', 'models', 'response']

import base64
import hashlib
import io
import os
import sys
from html import escape
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from http.server import ThreadingHTTPServer
    from typing import Any

try:
    from . import dnacurve
except ImportError:
    import dnacurve  # type: ignore[no-redef]

MAXBODY = 1 << 20
"""Maximum size in bytes of form data accepted by :py:func:`http_server`."""


PAGE = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="author" content="Christoph Gohlke">
<meta name="generator" content="dnacurve.py">
<meta name="robots" content="noarchive">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<style>
body {{min-width: 455px; margin: 0.5em; padding: 0.25em 0.5em 0 0.5em;}}
header {{display: flex; flex-wrap: wrap; align-items: baseline;
 padding-bottom: 0.4em;}}
header p a {{text-decoration: none; color: #000000;}}
header p a:hover {{text-decoration: underline; color: #E00000;}}
h1 {{margin: 0; padding: 0 0.5em 0 0;}}
h1 a {{text-decoration: none; color: #000000;}}
form {{display: flex; flex-direction: column; flex-wrap: wrap;
 background-color: #eeeeee; border: 1px solid #aaaaaa;
 padding: 1em 1em 0 1em;}}
form a {{font-weight: bold; margin-left: 0.3em;}}
input {{margin-left: 0.5em; min-width: 8em;}}
label {{font-weight: bold;}}
textarea {{width: 100%; height: 8em;}}
div.row {{display: flex; flex-wrap: wrap; justify-content: space-between;
 align-items: center; margin-top: 1em;}}
div.row div {{margin-bottom: 1em;}}
div.buttons {{white-space: nowrap; align-self: flex-end;
 margin-bottom: 1em; margin-left: auto;}}
div.content img {{width: 100%; max-width: 580px; padding: 0;}}
div.content pre {{font-size: 75%;}}
a:hover {{text-decoration: underline; color: #E00000;}}
</style>{heads}
<title>DNA Curvature Analysis v{version}</title>
</head>
<body>
<header>
<h1>DNA Curvature Analysis</h1>
<p>by <a href="https://www.cgohlke.com">Christoph Gohlke</a></p>
</header>
<main>
<form id="dnacurve" method="post">
<div>
<label for="seq">Sequence:</label>
<span>(max {maxlen:d} nucleotides)</span>
</div>
<div class="textarea">
<textarea name="seq" id="seq" rows="4" cols="50">{sequence}</textarea>
</div>
<div class="row">
<div>
<label for="mod">Model:</label>
<select name="mod" id="mod">
{models}
</select>
<a href="javascript:document.forms.dnacurve.q.value='models';
document.forms.dnacurve.submit()" rel="nofollow" title="Show models">?</a>
</div>
<div class="buttons">
<input type="reset" value="Reset" data-url="{url}"
 onclick="window.location=this.dataset.url">
<input type="submit" value="Submit">
<input type="hidden" name="q">
</div>
</div>
</form>
<div class="content">
{content}
</div>
</main>
</body>
</html>"""

HELP = """<p>This web application calculates the global 3D structure of a
DNA molecule from its nucleotide sequence according to the dinucleotide
wedge model.
Local bending angles and macroscopic curvature are analyzed.</p>
<p>Try the
<a href="" onclick="javascript:document.forms.dnacurve.seq.value='{s1}';
return false;">Kinetoplast</a> or
<a href="" onclick="javascript:document.forms.dnacurve.seq.value='{s2}';
return false;">Phased AAAAAA</a> sequences for example.</p>
<p>For each nucleotide at position i of the input sequence,
the following values are calculated:</p>
<ul>
<li>the <strong>3D coordinates</strong> of the helix axis and
5' Phosphate atoms of a B-DNA.</li>
<li>the <strong>curvature</strong>, which is the inverse of
the radius of a circle passing through helix axis coordinates at
i-10, i, and i+10, relative to the curvature in a nucleosome.</li>
<li>the <strong>curvature angle</strong> between the smoothed
base pair normal vectors at i-15 and i+15, relative to the curvature
in a nucleosome.</li>
<li>the local <strong>bend angle</strong> between the base pair
normal vectors at i-2 and i+2.</li>
</ul>
<p><strong>Output files</strong> of the DNA curvature analysis are:</p>
<ul>
<li>a plot of the helix backbone coordinates and curvature values.</li>
<li>all calculated values in CSV format.</li>
<li>the helix backbone coordinates in PDB format.</li>
</ul>
<div class="references">
<h3>References</h3>
<ul>
<li><a href="https://www.ncbi.nlm.nih.gov/pubmed/2006170">Curved DNA
without A-A: experimental estimation of all 16 DNA wedge angles</a>.
<br>Bolshoy A. et al; Proc Natl Acad Sci USA 88; 2312-6 (1991)</li>
<li><a href="https://www.ncbi.nlm.nih.gov/pubmed/7816643">Bending and
curvature calculations in B-DNA</a>.<br>Goodsell DS; Dickerson RE;
Nucleic Acids Res 22; 5497-503 (1994)</li>
<li><a href="https://www.ncbi.nlm.nih.gov/pubmed/3271483">A comparison
of six DNA bending models</a>.<br>Tan RK; Harvey SC;
J Biomol Struct Dyn 5; 497-512 (1987)</li>
<li><a href="https://www.ncbi.nlm.nih.gov/pubmed/3456570">Curved DNA:
design, synthesis, and circularization</a>.<br>Ulanovsky L. et al;
Proc Natl Acad Sci USA 83; 862-6 (1986)</li>
</ul>
</div>
<div class="disclaimer">
<h3>Disclaimer</h3>
<p>Because this service is provided free of charge, there is no
warranty for the service, to the extent permitted by applicable law.
The service is provided &quot;as is&quot; without warranty of any kind,
either expressed or implied, including, but not limited to, the implied
warranties of merchantability and fitness for a particular purpose.
The entire risk as to the quality and performance is with you.</p>
</div>
<div class="about">
<h3>About</h3>
<p>DNA Curvature Analysis version {version} by
<a href="https://www.cgohlke.com">Christoph Gohlke</a>.
Source code is available on
<a href="https://github.com/cgohlke/dnacurve">GitHub</a>.</p>
</div>"""

RESULTS = """<!--h2>Results for {fname}</h2-->
<img src="data:{mime};name={fname}.{imageext};base64,{plot}" alt="Plot">
<ul>
<li><a href='data:text/csv;name={fname}.csv;base64,{csv}'
download='{fname}.csv'>Calculated values</a> (CSV format)</li>
<li><a href='data:chemical/x-pdb;name={fname}.pdb;base64,{pdb}'
download='{fname}.pdb'>Helix coordinates</a> (PDB format)</li>
</ul>"""


def response(
    form: Any,
    /,  # for compatibility
    url: str,
    *,
    template: str | None = None,
    help: str | None = None,  # noqa: A002
    maxlen: int | None = None,
    heads: str = '',
) -> str:
    """Return HTML document from submitted form data.

    Parameters:
        form:
            Mapping of form fields, for example, Flask ``request.form``.
        url:
            URL of web application.
        template:
            HTML page template. The default is :py:const:`dnacurve.web.PAGE`.
        help:
            Help text. The default is :py:const:`dnacurve.web.HELP`.
        maxlen:
            Maximum length of DNA sequence.
            The default is the ``DNACURVE_MAXLEN`` environment variable
            or :py:const:`dnacurve.MAXLEN`.
        heads:
            Additional HTML page head sections.

    """
    if template is None:
        template = PAGE
    if help is None:
        help = HELP  # noqa: A001
    if maxlen is None:
        maxlen = env_maxlen()

    seq = form.get('seq', '').strip()
    mod = form.get('mod', '')

    if form.get('q', '') == 'version':
        content = f'<p>Version: {dnacurve.__version__}</p>'
    elif form.get('q', '') == 'models':
        content = models()
    elif seq:
        content = analyze(seq, mod, maxlen)
    else:
        content = help.format(
            version=dnacurve.__version__,
            s1=''.join(dnacurve.Sequence.KINETOPLAST.split())[:maxlen],
            s2=(dnacurve.Sequence.PHASED_AAAAAA * 14)[:maxlen],
        )

    models_list = []
    for model in dnacurve.MODELS:
        if model == mod:
            option = '<option value="{}" selected="selected">{}</option>'
        else:
            option = '<option value="{}">{}</option>'
        label = getattr(dnacurve.Model, model)['name']
        models_list.append(option.format(escape(model), escape(label)))

    return template.format(
        sequence=escape(seq),
        models='\n'.join(models_list),
        content=content,
        url=escape(url, quote=True),
        version=dnacurve.__version__,
        heads=heads.strip(),
        maxlen=maxlen,
    )


def models() -> str:
    """Return curvature models as HTML string."""
    parts = ['<h2>Curvature Models</h2>']
    for model in dnacurve.MODELS:
        lines = str(dnacurve.Model(model)).splitlines()
        parts.append(f'<h3>{escape(lines[0])}</h3>')
        parts.append('<pre>{}</pre>'.format(escape('\n'.join(lines[1:]))))
    return '\n'.join(parts)


def analyze(
    sequence: str,
    model: str,
    /,
    maxlen: int = dnacurve.MAXLEN,
    *,
    template: str | None = None,
    imageformat: str = 'svg',
) -> str:
    """Return results of DNA curvature analysis as HTML string.

    Parameters:
        sequence:
            DNA sequence to analyze.
        model:
            Name of DNA curvature model.
        maxlen:
            Maximum length of DNA sequence to analyze.
        template:
            HTML template for results.
            The default is :py:const:`dnacurve.web.RESULTS`.
        imageformat:
            Format of embedded images. Either ``'svg'`` (default) or ``'png'``.

    """
    if template is None:
        template = RESULTS
    try:
        seq = dnacurve.Sequence(sequence)
        if len(seq) > maxlen:
            msg = 'sequence is too long'
            raise ValueError(msg)
        if len(seq) < 10:
            msg = 'sequence is too short'
            raise ValueError(msg)
        name = hashlib.md5(seq.string.encode('ascii')).hexdigest()
        seq.name = name[:13]
        fname = name + str(dnacurve.MODELS.index(model))
        mod = dnacurve.Model(model)
        results = dnacurve.CurvedDNA(seq, mod, maxlen=maxlen)
        with io.BytesIO() as fh:
            results.plot(fh, imageformat=imageformat)
            plot = b64encode(fh.getvalue())
        csv = b64encode(results.csv())
        pdb = b64encode(results.pdb())
    except Exception as exc:
        # raise
        msgs = str(exc).splitlines() or [type(exc).__name__]
        text = msgs[0][:1].upper() + msgs[0][1:]
        details = '\n'.join(msgs[1:])
        return (
            f'<h2>Error</h2><p>{escape(text, quote=True)}</p>'
            f'<pre>{escape(details, quote=True)}</pre>'
        )
    mime = {'svg': 'image/svg+xml', 'png': 'image/png'}[imageformat]
    return template.format(
        plot=plot,
        pdb=pdb,
        csv=csv,
        fname=fname,
        mime=mime,
        imageext=imageformat,
    )


def env_maxlen() -> int:
    """Return maximum sequence length from DNACURVE_MAXLEN or default."""
    value = os.environ.get('DNACURVE_MAXLEN', '').strip()
    if not value:
        return dnacurve.MAXLEN
    try:
        maxlen = int(value)
    except ValueError:
        maxlen = 0
    if maxlen < 1:
        msg = f'invalid DNACURVE_MAXLEN {value!r}'
        raise ValueError(msg)
    return maxlen


def b64encode(arg: str | bytes, /) -> str:
    """Return base64-encoded string of argument.

    Parameters:
        arg: Bytes-like object or ASCII string to encode.

    """
    b = arg.encode('ascii') if isinstance(arg, str) else arg
    return base64.b64encode(b).decode(errors='strict')


def webbrowser(url: str, /, delay: float = 1.0) -> None:
    """Open url in web browser after delay.

    Parameters:
        url:
            URL to open in web browser.
        delay:
            Delay in seconds before opening web browser.

    """
    import threading
    import webbrowser

    threading.Timer(delay, lambda: webbrowser.open(url)).start()


def serve(
    url: str,
    /,
    *,
    open_browser: bool = True,
    maxlen: int | None = None,
) -> int:
    """Run web application in local http.server.

    Parameters:
        url:
            URL at which the web application is served.
        open_browser:
            Open ``url`` in web browser.
        maxlen:
            Maximum length of DNA sequence.

    """
    server = http_server(url, maxlen)
    print('Running web application at', url)  # noqa: T201
    if open_browser:
        webbrowser(url)
    with server:
        server.serve_forever()
    return 0


def http_server(url: str, maxlen: int | None = None, /) -> ThreadingHTTPServer:
    """Return http.server serving web application at root of url."""
    from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
    from urllib.parse import parse_qs, urlparse

    class Handler(BaseHTTPRequestHandler):
        def do_GET(self) -> None:
            self._respond(urlparse(self.path).query)

        def do_POST(self) -> None:
            try:
                length = int(self.headers.get('Content-Length', 0))
            except ValueError:
                self.send_error(400)
                return
            if length < 0 or length > MAXBODY:
                self.send_error(413)
                return
            self._respond(self.rfile.read(length).decode(errors='replace'))

        def _respond(self, query: str) -> None:
            if urlparse(self.path).path != '/':
                self.send_error(404)
                return
            form = {k: v[0] for k, v in parse_qs(query).items()}
            body = response(form, url, maxlen=maxlen).encode()
            self.send_response(200)
            self.send_header('Content-Type', 'text/html; charset=utf-8')
            self.send_header('Content-Length', str(len(body)))
            self.end_headers()
            self.wfile.write(body)

    return ThreadingHTTPServer(host_port(url), Handler)


def host_port(url: str, /) -> tuple[str, int]:
    """Return host name and port of url."""
    from urllib.parse import urlparse

    urlp = urlparse(url)
    if urlp.hostname is None or urlp.port is None:
        msg = f'invalid URL {url!r}'
        raise ValueError(msg)
    return urlp.hostname, urlp.port


def main(
    url: str | None = None,
    /,
    *,
    open_browser: bool = True,
    maxlen: int | None = None,
) -> int:
    """Run web application in local http.server.

    Parameters:
        url:
            URL at which the web application is served.
            The default is 'http://127.0.0.1:5001/'.
        open_browser:
            Open ``url`` in web browser.
        maxlen:
            Maximum length of DNA sequence.
            The default is the ``DNACURVE_MAXLEN`` environment variable
            or :py:const:`dnacurve.MAXLEN`.

    """
    if url is None:
        url = 'http://127.0.0.1:5001/'
    return serve(url, open_browser=open_browser, maxlen=maxlen)


if __name__ == '__main__':
    sys.exit(main())
