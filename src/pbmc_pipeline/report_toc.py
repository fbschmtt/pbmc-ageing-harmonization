"""Build a report navigation list from headings in rendered HTML."""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from html import escape
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import quote


def _unique_heading_ids(document: str) -> str:
    """Give rendered headings distinct targets without rewriting the rest of the HTML."""
    class Locations(HTMLParser):
        def __init__(self):
            super().__init__(convert_charrefs=True)
            self.offsets = [0]
            for line in document.splitlines(keepends=True):
                self.offsets.append(self.offsets[-1] + len(line))
            self.headings = []
            self.other_ids = set()
            self.current = None

        def position(self):
            line, column = self.getpos()
            return self.offsets[line - 1] + column

        def handle_starttag(self, tag, attrs):
            attributes = dict(attrs)
            if tag in {'h1', 'h2', 'h3', 'h4'}:
                self.current = [self.position(), self.get_starttag_text(), attributes.get('id')]
            elif attributes.get('id'):
                self.other_ids.add(attributes['id'])

        def handle_endtag(self, tag):
            if self.current is not None and tag in {'h1', 'h2', 'h3', 'h4'}:
                self.headings.append((*self.current, self.position()))
                self.current = None

    parser = Locations()
    parser.feed(document)
    reserved = parser.other_ids | {old for _, _, old, _ in parser.headings if old}
    used = set(parser.other_ids)
    edits = []
    for number, (start, tag, old, end) in enumerate(parser.headings, 1):
        anchor = old or f'report-heading-{number}'
        if anchor in used or (not old and anchor in reserved):
            base = anchor
            suffix = 2
            while anchor in used or anchor in reserved:
                anchor = f'{base}--{suffix}'
                suffix += 1
        used.add(anchor)
        href_target = quote(anchor, safe='-._~')
        if anchor == old and href_target == anchor:
            continue
        if anchor == old:
            new_tag = tag
        elif old:
            new_tag = re.sub(r'(?<![\w:-])id\s*=\s*(?:(["\']).*?\1|[^\s>]+)', f'id="{escape(anchor, quote=True)}"', tag, count=1)
        else:
            new_tag = tag[:-1] + f' id="{escape(anchor, quote=True)}">'
        body = document[start + len(tag):end]
        if old:
            def update_anchor(match, target=href_target):
                link = match.group()
                if re.search(r'\bclass\s*=\s*(["\'])[^"\']*\banchor-link\b[^"\']*\1', link):
                    return re.sub(r'\bhref\s*=\s*(["\'])#[^"\']*\1', f'href="#{escape(target, quote=True)}"', link, count=1)
                return link
            body = re.sub(r'<a\b[^>]*>', update_anchor, body, flags=re.IGNORECASE)
        edits.append((start, end, new_tag + body))
    pieces = []
    position = 0
    for start, end, replacement in edits:
        pieces.extend((document[position:start], replacement))
        position = end
    pieces.append(document[position:])
    return ''.join(pieces)


class _HeadingParser(HTMLParser):
    """Collect rendered H2-H4 headings and their anchor IDs."""

    def __init__(self, *, minimum_level: int = 2) -> None:
        super().__init__(convert_charrefs=True)
        self.minimum_level = minimum_level
        self.headings: list[tuple[int, str, str]] = []
        self._current: tuple[int, str, list[str]] | None = None
        self._skip_anchor = False
        self._stack: list[tuple[str, str | None]] = []

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        attributes = dict(attrs)
        if tag in {f"h{level}" for level in range(self.minimum_level, 5)}:
            inherited_id = next(
                (anchor for _, anchor in reversed(self._stack) if anchor), ""
            )
            self._current = (int(tag[1]), attributes.get("id") or inherited_id, [])
        elif self._current is not None and tag == "a":
            self._skip_anchor = "anchor-link" in (attributes.get("class") or "").split()
        if tag not in {
            "area", "base", "br", "col", "embed", "hr", "img", "input", "link",
            "meta", "param", "source", "track", "wbr",
        }:
            self._stack.append((tag, attributes.get("id")))

    def handle_data(self, data: str) -> None:
        if self._current is not None and not self._skip_anchor:
            self._current[2].append(data)

    def handle_endtag(self, tag: str) -> None:
        if self._current is not None and tag == f"h{self._current[0]}":
            level, anchor, pieces = self._current
            title = " ".join("".join(pieces).split()).replace("¶", "").strip()
            if title:
                if not anchor:
                    anchor = re.sub(r"[^a-z0-9]+", "-", title.casefold()).strip("-")
                self.headings.append((level, anchor, title))
            self._current = None
        elif tag == "a":
            self._skip_anchor = False
        for index in range(len(self._stack) - 1, -1, -1):
            if self._stack[index][0] == tag:
                del self._stack[index:]
                break


def set_notebook_title(notebook_path: Path, title: str) -> None:
    """Set the document title used by nbconvert for the browser tab."""
    import nbformat

    notebook = nbformat.read(notebook_path, as_version=4)
    notebook.metadata["title"] = title
    nbformat.write(notebook, notebook_path)


@dataclass
class _TocNode:
    level: int
    anchor: str
    title: str
    children: list[_TocNode] = field(default_factory=list)


def _render_toc_items(headings: list[tuple[int, str, str]]) -> str:
    sections: list[_TocNode] = []
    stack: list[_TocNode] = []
    for level, anchor, title in headings:
        node = _TocNode(level, anchor, title)
        while stack and stack[-1].level >= level:
            stack.pop()
        if stack:
            stack[-1].children.append(node)
        else:
            sections.append(node)
        stack.append(node)

    def render(node: _TocNode) -> str:
        target = quote(node.anchor, safe='-._~')
        link = f'<a href="#{escape(target, quote=True)}">{escape(node.title)}</a>'
        nested = ""
        if node.children:
            nested = "<ul>" + "".join(render(child) for child in node.children) + "</ul>"
        return f"<li>{link}{nested}</li>"

    return "".join(render(section) for section in sections)


def populate_html_toc(
    html_path: Path,
    *,
    placeholder: str = "<!-- REPORT_TOC_PLACEHOLDER -->",
    minimum_heading_level: int = 2,
) -> None:
    """Replace a report TOC placeholder with links derived from HTML headings.

    Place ``placeholder`` inside the report's TOC list. The final rendered HTML
    is parsed so conditional and programmatically emitted notebook headings are
    included without maintaining a second list of section names. By default,
    include H2-H4; reports with semantic H1 model headings can start at H1.
    """
    if minimum_heading_level not in {1, 2, 3, 4}:
        raise ValueError("minimum_heading_level must be between 1 and 4")
    document = html_path.read_text()
    if placeholder not in document:
        raise ValueError(f"Report TOC placeholder is missing from {html_path}")
    document = _unique_heading_ids(document)
    parser = _HeadingParser(minimum_level=minimum_heading_level)
    parser.feed(document)
    if not parser.headings:
        raise ValueError(f"No report headings were found in {html_path}")
    html_path.write_text(document.replace(placeholder, _render_toc_items(parser.headings), 1))
