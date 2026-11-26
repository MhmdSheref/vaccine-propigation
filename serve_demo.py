"""Lightweight local web server for the mRNA-LNP Transport interactive web demo.

Usage:
    python3 serve_demo.py [--port 8080] [--no-browser]
"""

import sys
import os
import argparse
import webbrowser
from http.server import HTTPServer, SimpleHTTPRequestHandler


class QuietHandler(SimpleHTTPRequestHandler):
    def log_message(self, format, *args):
        # Concise logging
        sys.stderr.write(f"[RAD-Demo] {self.address_string()} - {args[0]}\n")


def run_server(port: int = 8080, open_browser: bool = True):
    web_dir = os.path.dirname(os.path.abspath(__file__))
    os.chdir(web_dir)

    server_address = ("", port)
    try:
        httpd = HTTPServer(server_address, QuietHandler)
    except OSError:
        # Try port + 1 if busy
        port += 1
        httpd = HTTPServer(("", port), QuietHandler)

    url = f"http://localhost:{port}/web_demo.html"
    print("=" * 65)
    print("  mRNA-LNP Biotransport Interactive Web Simulation Server")
    print(f"  Access URL: {url}")
    print("  Press Ctrl+C to stop the server.")
    print("=" * 65)

    if open_browser:
        try:
            webbrowser.open(url)
        except Exception:
            pass

    try:
        httpd.serve_forever()
    except KeyboardInterrupt:
        print("\nServer stopped.")
        httpd.server_close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Serve the mRNA-LNP interactive web simulation.")
    parser.add_argument("--port", type=int, default=8080, help="Port to bind (default: 8080)")
    parser.add_argument("--no-browser", action="store_true", help="Do not automatically launch web browser")
    args = parser.parse_args()

    run_server(port=args.port, open_browser=not args.no_browser)
