"""Check the rendered tree, including generated module pages and fragments."""

from html.parser import HTMLParser
from pathlib import Path
import re
from urllib.parse import unquote, urljoin, urlsplit


class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.ids = set()
        self.urls = set()

    def handle_starttag(self, tag, attrs):
        data = dict(attrs)
        if "id" in data:
            self.ids.add(data["id"])
        if "data-switch" in data:
            return  # The other version is present only in a combined deployment.
        for key in ("src", "href"):
            if data.get(key):
                self.urls.add(data[key])


def check_site(root, base):
    base = base.rstrip("/") + "/"
    pages = {}
    for file in root.rglob("*.html"):
        url = base + file.relative_to(root).as_posix().removesuffix("index.html")
        page = Links()
        page.feed(file.read_text())
        pages[url] = page
    errors = set()
    for url, page in pages.items():
        for link in page.urls:
            target = urlsplit(urljoin(url, link))
            if target.netloc or target.scheme:
                continue
            path = unquote(target.path)
            if path in pages:
                if target.fragment and unquote(target.fragment) not in pages[path].ids:
                    errors.add(f"{url} -> {link}")
            elif not path.startswith(base) or not (root / path[len(base) :]).is_file():
                errors.add(f"{url} -> {link}")
    if not pages or errors:
        raise ValueError(f"{len(errors)} broken links\n" + "\n".join(sorted(errors)))
    print("Checked links and anchors on", len(pages), "pages")


def check_readmes(sync=False):
    for path in [
        Path("README.md"),
        Path("python/README.md"),
        Path("examples/README.md"),
    ]:
        text = path.read_text()

        def render(match):
            filename = match[2]
            code = (Path("examples") / filename).read_text().strip()
            return match[1] + code + "\n```"

        updated, count = re.subn(
            r"(<!-- example: ([\w.]+) -->\n```\w+\n).*?\n```", render, text, flags=re.S
        )
        if count != text.count("<!-- example:"):
            raise ValueError(f"Malformed example marker in {path}")
        if text != updated:
            if not sync:
                raise ValueError(
                    f"Stale example in {path}. Run pixi run -e docs docs-sync"
                )
            path.write_text(updated)
        text = re.sub(r"```.*?```", "", text, flags=re.S)
        for href in re.findall(r"\[[^\]\n]*\]\(([^)#]+)", text):
            if ":" not in href and not (path.parent / href).exists():
                raise ValueError(f"{path}: broken link {href}")


if __name__ == "__main__":
    check_readmes(sync=True)
