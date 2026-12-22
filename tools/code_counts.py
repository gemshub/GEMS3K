#!/usr/bin/env python3
"""Counts what makes the library hard to maintain, and compares it with the highest allowed values.

    code_counts.py                 show each count with its allowed value
    code_counts.py --check         the same; the exit code is 1 if a count is above its allowed value
    code_counts.py --list goto     show each place that a count is made of
    code_counts.py --lower         write lower allowed values where a count went down

The allowed values are in code_counts.txt beside this script. To raise a value, change it there by hand and give the
reason in the same line. Needs only Python 3.
"""
import argparse
import os
import re
import sys
from collections import namedtuple

HERE = os.path.dirname(os.path.abspath(__file__))
LONG = 200   # a function with more lines is long
MARGIN = {"optima_function_lines": 50}   # a count can be this much above its allowed value, so that a small fix passes
Function = namedtuple("Function", "name file start lines")


def blank(text):
    """The code without comments, strings and characters. Each line keeps its number."""
    pattern = re.compile(r'//(?:\\\n|[^\n])*|/\*.*?\*/|R"(\w*)\(.*?\)\1"|"(?:\\.|[^"\\\n])*"|(?<![0-9A-Za-z_])\'(?:\\.|[^\'\\\n])+\'', re.S)

    def replace(m):
        s = m.group(0)
        if s[0] == "/":
            return re.sub(r"[^\n]+", " ", s)
        return '""' + "\n" * s.count("\n") if s[0] in '"R' else "' '"
    return pattern.sub(replace, text)


def first_branches(code):
    """The code without preprocessor lines, and with the first branch of each #if only, so that the braces match."""
    out, stack, joined = [], [], False
    for line in code.split("\n"):
        directive = re.match(r"\s*#\s*(\w+)\s*(.*)", line)
        if joined or directive:
            if directive and not joined:
                word, rest = directive.groups()
                if word in ("if", "ifdef", "ifndef"):
                    stack.append(rest.strip() != "0")
                elif word in ("else", "elif") and stack:
                    # after "#if 0" the next branch is the first one that counts
                    stack[-1] = None if stack[-1] in (True, None) else True
                elif word == "endif" and stack:
                    stack.pop()
            joined = line.rstrip().endswith("\\")
            out.append("")
        else:
            out.append(line if all(stack) else "")
    return "\n".join(out)


def functions(code, file):
    """All functions with a body. A function inside another one (a lambda) belongs to the outer one."""
    text = first_branches(code)
    found, header = [], 0
    line_of = [0]
    for m in re.finditer("\n", text):
        line_of.append(m.end())

    def number(pos):
        lo, hi = 0, len(line_of)
        while lo + 1 < hi:
            mid = (lo + hi) // 2
            lo, hi = (mid, hi) if line_of[mid] <= pos else (lo, mid)
        return lo + 1

    def close(pos):
        depth = 0
        for m in re.compile(r"[{}]").finditer(text, pos):
            depth += 1 if m.group() == "{" else -1
            if depth == 0:
                return m.end()
        return len(text)

    pos = 0
    token = re.compile(r"[{};]")
    while True:
        m = token.search(text, pos)
        if not m:
            return found
        if m.group() != "{":
            pos = header = m.end()
            continue
        head = text[header:m.start()]
        plain = re.sub(r"\b(public|private|protected)\s*:", "", head)
        call = re.search(r"((?:[A-Za-z_]\w*\s*(?:<[^<>()]*>)?\s*::\s*)*(?:operator\s*(?:\(\s*\)|[^\s\w(]+|[\w ]+)|~?\s*[A-Za-z_]\w*))\s*\(", plain)
        scope = re.match(r"\s*(?:template\s*<.*?>\s*)?(?:typedef\s+)?(?:inline\s+)?(namespace|class|struct|union|extern)\b", plain, re.S)
        if scope and (scope.group(1) in ("namespace", "extern") or not re.search(r"\)\s*(const|noexcept|override|\s)*$", plain)):
            pos = header = m.end()          # look inside
            continue
        if not call or re.match(r"\s*(typedef\s+)?enum\b", plain) or re.search(r"=\s*$", plain):
            pos = close(m.start())          # an enum or a table of values
            continue
        # a member that is set with braces in a constructor: name{ value }
        if re.search(r"\)\s*:[^:]", plain) and re.search(r"[:,]\s*[A-Za-z_]\w*\s*$", plain):
            pos = close(m.start())
            continue
        start = header + len(head) - len(head.lstrip())
        pos = close(m.start())
        name = re.sub(r"\s+", "", call.group(1))
        found.append(Function(name, file, number(start), number(pos - 1) - number(start) + 1))
        header = pos


def struct_members(code, struct):
    """The data members of a plain struct, one entry for each name."""
    m = re.search(r"\bstruct\s+%s\b[^;{]*\{" % struct, code)
    if not m:
        return []
    depth, end = 1, m.end()
    while depth:
        depth += {"{": 1, "}": -1}.get(code[end], 0)
        end += 1
    body = re.sub(r"\{[^{}]*\}", "", re.sub(r"^\s*#.*$", "", code[m.end():end - 1], flags=re.M))
    first = code.count("\n", 0, m.end()) + 1
    members = []
    offset = 0
    for part in body.split(";"):
        # a declaration "type a, b[3] = value" without parentheses
        flat = re.sub(r"=[^,]*", "", part)
        if flat.strip() and "(" not in flat and not re.match(r"\s*(using|typedef|static|friend)\b", flat):
            at = first + body.count("\n", 0, offset + len(part))
            for name in flat.split(","):
                word = re.search(r"([A-Za-z_]\w*)\s*(\[[^\]]*\]\s*)*$", name.strip())
                if word:
                    members.append((at, word.group(1)))
        offset += len(part) + 1
    return members


def count(source):
    """All counts: name -> (value, places)."""
    code, original, funcs = {}, {}, []
    for file in sorted(os.listdir(source)):
        if file.endswith((".cpp", ".h")):
            with open(os.path.join(source, file), encoding="utf-8", errors="replace") as f:
                text = f.read()
            code[file], original[file] = blank(text), text.split("\n")
            funcs += functions(code[file], file)

    def words(pattern):
        places = []
        for file, text in code.items():
            for m in re.finditer(pattern, text, re.M):
                line = text.count("\n", 0, m.start()) + 1
                places.append("%s:%d %s" % (file, line, " ".join(original[file][line - 1].split())[:120]))
        return len(places), places

    result = {}
    result["thread_local"] = words(r"(?<!extern )\bthread_local\b")
    result["environment_reads"] = words(r"\bgetenv\s*\(")
    result["goto"] = words(r"\bgoto\s+\w+\s*;")

    settings = struct_members(code.get("ms_multi.h", ""), "BASE_PARAM")
    result["settings"] = (len(settings), ["ms_multi.h:%d %s" % s for s in settings])

    long_ones = sorted((f for f in funcs if f.lines > LONG), key=lambda f: -f.lines)
    result["long_functions"] = (len(long_ones), ["%s:%d %s, %d lines" % (f.file, f.start, f.name, f.lines) for f in long_ones])

    optima = [f for f in funcs if f.name.endswith("::CalculateEquilibriumStateOptima")]
    result["optima_function_lines"] = (sum(f.lines for f in optima), ["%s:%d %s" % (f.file, f.start, f.name) for f in optima])

    methods = {}
    for f in funcs:
        if "::" in f.name:
            owner, name = f.name.rsplit("::", 1)
            methods.setdefault(owner, set()).add(name)
    double = [(owner, name) for owner in ("TActivity", "TKinetics")
              for name in sorted(methods.get(owner, set()) & methods.get("TMultiBase", set()) - {"set_def"})]
    result["duplicate_methods"] = (len(double), ["TMultiBase::%s and %s::%s" % (n, o, n) for o, n in double])
    return result


def read_allowed(path):
    """The lines of the file, and name -> value."""
    with open(path, encoding="utf-8") as f:
        lines = f.read().splitlines()
    allowed = {}
    for line in lines:
        m = re.match(r"(\w+)\s+(\d+)\b", line)
        if m:
            allowed[m.group(1)] = int(m.group(2))
    return lines, allowed


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--check", action="store_true", help="exit code 1 if a count is above its allowed value")
    parser.add_argument("--list", metavar="NAME", help="show the places of one count")
    parser.add_argument("--lower", action="store_true", help="write lower allowed values where a count went down")
    parser.add_argument("--source", default=os.path.join(HERE, "..", "GEMS3K"), help="folder with the library sources")
    parser.add_argument("--allowed", default=os.path.join(HERE, "code_counts.txt"), help="file with the allowed values")
    args = parser.parse_args()

    counts = count(args.source)
    if args.list:
        if args.list not in counts:
            sys.exit("No count '%s'. Names: %s" % (args.list, ", ".join(counts)))
        print("\n".join(counts[args.list][1]))
        return 0

    # a name that is missing on one side, or a count that finds nothing, means that the check does not work
    lines, allowed = read_allowed(args.allowed)
    errors = ["%s is not in %s" % (n, os.path.basename(args.allowed)) for n in counts if n not in allowed]
    errors += ["%s has no count in this script" % n for n in allowed if n not in counts]
    errors += ["%s: found nothing, the script does not read the sources correctly" % n
               for n in ("settings", "optima_function_lines", "long_functions") if not counts[n][0]]
    higher = [n for n in counts if n in allowed and counts[n][0] > allowed[n] + MARGIN.get(n, 0)]
    lower = [n for n in counts if n in allowed and counts[n][0] < allowed[n]]

    print("%-24s %8s %8s" % ("count", "now", "allowed"))
    for name, (value, _) in counts.items():
        note = "  HIGHER" if name in higher else "  lower" if name in lower else ""
        if name in MARGIN:
            note = "  (+%d margin)" % MARGIN[name] + note
        print("%-24s %8d %8s%s" % (name, value, allowed.get(name, "-"), note))
    for e in errors:
        print("ERROR: " + e)
    if higher:
        print("\nHigher than allowed: %s.\nSee the places with --list NAME. Remove the addition, or raise the value in %s and give the "
              "reason in the same line." % (", ".join(higher), os.path.basename(args.allowed)))
    if lower and args.lower and not errors:
        out = [re.sub(r"^(\w+\s+)\d+", lambda m: m.group(1) + str(counts[m.group(1).strip()][0]), l)
               if l.split()[:1] and l.split()[0] in lower else l for l in lines]
        with open(args.allowed, "w", encoding="utf-8") as f:
            f.write("\n".join(out) + "\n")
        print("\nLowered: " + ", ".join(lower))
    elif lower:
        print("\nLower than allowed: %s. Run with --lower to keep the gain." % ", ".join(lower))
    return 1 if errors or (args.check and higher) else 0


if __name__ == "__main__":
    sys.exit(main())
