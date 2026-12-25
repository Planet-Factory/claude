"""Checks the links and file paths in the repository's Markdown files.

    python .github/check_docs.py          links to files and headings, and the paths named in the text
    python .github/check_docs.py --web    links to websites (needs the internet)

Each problem is printed with its file and line; the exit code is 1 if there are any.
Needs only Python and git."""
import concurrent.futures, fnmatch, os, posixpath, re, subprocess, sys
import urllib.error, urllib.parse, urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# folders a path in the text may start from, besides the document's own folder
PATH_BASES = ['', 'model', 'docs', 'docs/research']
# the research record is kept as written and names files that no longer exist: only its links are checked
PATHS_NOT_CHECKED = ['docs/research/*']
# paths the documents name that are rightly not in the repository
NOT_IN_REPOSITORY = [
    'output/',                         # made by a run
    'model/dist/CLAuDE_model/',        # made by build_app.py
    'self_test.txt',                   # written by CLAuDE.pyw --self-test
    'path/to/file.py',                 # a placeholder
]

FILE_TYPES = 'py|pyw|toml|md|txt|npz|png|ico|yml|bat|sh|command'
FENCE = re.compile(r'^ {0,3}(`{3,}|~{3,})[^\n]*\n.*?(?:^ {0,3}\1[`~]*[ \t]*$|\Z)', re.M | re.S)
CODE = re.compile(r'(?<!`)(`+)(?!`)(.+?)(?<!`)\1(?!`)', re.S)
COMMENT = re.compile(r'<!--.*?-->', re.S)
TARGET = r'(<[^>\n]*>|(?:[^\s()]|\([^\s()]*\))*)'
LINKS = [
    re.compile(r'\]\(\s*' + TARGET + r'(?:\s+(?:"[^"]*"|\'[^\']*\'))?\s*\)'),   # [text](target "title")
    re.compile(r'^ {0,3}\[[^\]\n]+\]:\s*(\S+)', re.M),                          # [name]: target
    re.compile(r'<[^>]*?\b(?:href|src)\s*=\s*["\']([^"\']*)["\']', re.I),       # <a href="target">
    re.compile(r'<(https?://[^>\s]+)>'),                                        # <https://...>
    re.compile(r'(?<![(<"\'\w])(https?://[^\s<>)"\'`]*[\w/])'),                 # https://... on its own
]
FILE_PATH = re.compile(r'(?<![\w./\\*-])((?:\./|\.\./)*[\w.*-]+(?:/[\w.*-]+)*\.(?:' + FILE_TYPES + r'))(?![\w/*-]|\.\w)')
FOLDER_PATH = re.compile(r'(?<!`)`((?:\./|\.\./)*[\w.-]+(?:/[\w.-]+)*/)`(?!`)')


def blank(match):
    '''spaces in place of the matched text, so that line numbers stay right'''
    return re.sub(r'[^\n]', ' ', match.group())


def git_files():
    '''the files in the repository, and new ones git doesn't ignore'''
    out = subprocess.run(['git', 'ls-files', '-z', '--cached', '--others', '--exclude-standard'],
                         cwd=ROOT, capture_output=True, check=True, encoding='utf-8').stdout
    return {f for f in out.split('\0') if f and os.path.exists(os.path.join(ROOT, f))}


def read(name):
    with open(os.path.join(ROOT, name), encoding='utf-8') as f:
        return f.read()


def anchors(text):
    '''the #names GitHub gives a document's headings, and any set in HTML'''
    text = COMMENT.sub(blank, FENCE.sub(blank, text))
    found = set(re.findall(r'<[^>]*?\b(?:id|name)\s*=\s*["\']([^"\']+)["\']', text))
    headings = re.findall(r'^ {0,3}#{1,6}[ \t]+(.+?)(?:[ \t]+#+)?[ \t]*$|^(?![ \t]*(?:[-*+>|#]|$))(.+)\n(?:=+|-+)[ \t]*$', text, re.M)
    for hashed, underlined in headings:
        title = re.sub(r'!?\[([^\]]*)\]\([^)]*\)', r'\1', hashed or underlined)
        title = re.sub(r'<[^>]+>', '', title)
        slug = re.sub(r'[^\w\- ]', '', title.strip().lower()).replace(' ', '-')
        name, n = slug, 0
        while name in found:            # a repeated heading gets -1, -2, ...
            n += 1
            name = f'{slug}-{n}'
        found.add(name)
    return found


def links(text):
    '''(line number, target) of every link outside code'''
    text = COMMENT.sub(blank, CODE.sub(blank, FENCE.sub(blank, text)))
    found = {(text.count('\n', 0, m.start(1)) + 1, m.group(1).strip('<>'))
             for pattern in LINKS for m in pattern.finditer(text)}
    return sorted(found)


def check_link(doc, target, files, folders):
    '''what is wrong with a link to a file or heading (None if nothing is)'''
    path, _, anchor = target.partition('#')
    path, anchor = urllib.parse.unquote(path.partition('?')[0]), urllib.parse.unquote(anchor)
    if not path:
        name = doc
    elif path.startswith('/'):          # GitHub starts these at the top of the repository
        name = posixpath.normpath(path.lstrip('/') or '.')
    else:
        name = posixpath.normpath(posixpath.join(posixpath.dirname(doc), path))
    if name not in files and name not in folders:
        return 'no such file or folder'
    if anchor:
        if name in folders:
            name = posixpath.normpath(posixpath.join(name, 'README.md'))
        if name.endswith('.md') and (name not in files or anchor not in anchors(read(name))):
            return f'no heading #{anchor} in {name}'
    return None


def check_paths(doc, text, files, folders):
    '''(line number, path) of every path in the text that leads nowhere'''
    for pattern in LINKS:               # link targets are checked as links
        text = pattern.sub(lambda m: m.group().replace(m.group(1), ' ' * len(m.group(1))) if m.group(1) else m.group(), text)
    known = files | folders
    for pattern in (FILE_PATH, FOLDER_PATH):
        for m in pattern.finditer(text):
            path = m.group(1)
            if path in NOT_IN_REPOSITORY:
                continue
            places = [posixpath.normpath(posixpath.join(base, path)) for base in [posixpath.dirname(doc)] + PATH_BASES]
            if not any(p in known or ('*' in p and fnmatch.filter(known, p)) for p in places):
                yield text.count('\n', 0, m.start(1)) + 1, path


def check_website(url):
    '''('broken' or 'unsure', why) for a web address, or None if it answers'''
    request = urllib.request.Request(url.partition('#')[0], headers={'User-Agent': 'Mozilla/5.0 (link check)'})
    problem = None
    for _ in range(2):
        try:
            with urllib.request.urlopen(request, timeout=20):
                return None
        except urllib.error.HTTPError as e:
            if e.code in (404, 410):
                return 'broken', f'HTTP {e.code}'
            problem = 'unsure', f'HTTP {e.code}'      # often a site that turns scripts away
        except (OSError, ValueError) as e:
            problem = 'unsure', str(e)
    return problem


def main():
    web = '--web' in sys.argv[1:]
    files = git_files()
    folders = {'.'}
    for f in files:
        while f := posixpath.dirname(f):
            folders.add(f)
    docs = sorted(f for f in files if f.endswith('.md'))
    problems, count, websites = [], 0, {}
    for doc in docs:
        text = read(doc)
        for line, target in links(text):
            if re.match(r'https?://', target, re.I):
                websites.setdefault(target, []).append((doc, line))
            elif not re.match(r'[a-z][a-z0-9+.-]*:', target, re.I) and not web:
                count += 1
                if problem := check_link(doc, target, files, folders):
                    problems.append((doc, line, f'link to {target}: {problem}'))
        if not web and not any(fnmatch.fnmatch(doc, p) for p in PATHS_NOT_CHECKED):
            problems += [(doc, line, f'{path}: no such file or folder') for line, path in check_paths(doc, text, files, folders)]
    if web:
        count = len(websites)
        with concurrent.futures.ThreadPoolExecutor(8) as pool:
            for (url, places), result in zip(websites.items(), pool.map(check_website, websites)):
                for doc, line in places if result else []:
                    if result[0] == 'broken':
                        problems.append((doc, line, f'link to {url}: {result[1]}'))
                    else:
                        print(f'could not check  {doc}:{line}: {url}: {result[1]}')
    for doc, line, problem in sorted(problems):
        print(f'BROKEN  {doc}:{line}: {problem}')
    print(f'{len(docs)} Markdown files, {count} {"websites" if web else "links to files and headings"}: '
          + (f'{len(problems)} broken' if problems else 'all checks passed'))
    return 1 if problems else 0


if __name__ == '__main__':
    sys.exit(main())
