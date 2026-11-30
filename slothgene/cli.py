"""Command line entry point."""

from __future__ import annotations

import argparse
import sys
import webbrowser
from pathlib import Path


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(prog="slothgene", description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    serve = sub.add_parser("serve", help="run the local web app")
    serve.add_argument("workspace", nargs="?", default=".",
                       help="folder of designs to open (default: current directory)")
    serve.add_argument("--port", type=int, default=8737)
    serve.add_argument("--host", default="127.0.0.1")
    serve.add_argument("--no-browser", action="store_true")

    info = sub.add_parser("info", help="summarise a design file")
    info.add_argument("path")

    dig = sub.add_parser("digest", help="cut a design with restriction enzymes")
    dig.add_argument("path")
    dig.add_argument("enzymes", nargs="+")

    db = sub.add_parser("db", help="manage the feature database")
    dbsub = db.add_subparsers(dest="db_command", required=True)
    h = dbsub.add_parser("harvest", help="learn features from your own files")
    h.add_argument("paths", nargs="+")
    h.add_argument("--force", action="store_true")
    f = dbsub.add_parser("fetch", help="download a public reference set")
    f.add_argument("source", choices=["fpbase"])
    dbsub.add_parser("stats", help="show what the database holds")
    dbsub.add_parser("consolidate", help="merge entries that share a sequence")
    sr = dbsub.add_parser("search", help="look up an element by name or alias")
    sr.add_argument("text")

    al = sub.add_parser("align", help="compare sequencing results to a design")
    al.add_argument("reference")
    al.add_argument("results", nargs="+",
                    help="assemblies (.fasta), reads (.fastq) or traces (.ab1)")

    asm = sub.add_parser("assemble", help="plan a ligation or Gibson assembly")
    asm.add_argument("parts", nargs="+", help="design files to assemble")
    asm.add_argument("--enzymes", nargs="*", default=[],
                     help="cut each part with these first (ligation)")
    asm.add_argument("--gibson", action="store_true",
                     help="join by terminal homology instead")
    # Resolved where gibson is imported, so --help does not pay for
    # loading the assembly stack.
    asm.add_argument("--homology", type=int, default=None,
                     help="bases of shared end each junction needs")

    ann = sub.add_parser("annotate", help="annotate a design from the database")
    ann.add_argument("path")
    ann.add_argument("--out", help="write the annotated record here (.gb)")
    ann.add_argument("--no-fuzzy", action="store_true")

    args = parser.parse_args(argv)

    if args.command == "serve":
        from .web.server import serve as run
        url = f"http://{args.host}:{args.port}/"
        print(f"slothgene serving {Path(args.workspace).resolve()}\n  {url}")
        if not args.no_browser:
            webbrowser.open(url)
        run(args.workspace, host=args.host, port=args.port)
        return 0

    from .io import registry

    if args.command == "info":
        rec = registry.read(args.path)
        print(f"{rec.name}: {len(rec):,} bp "
              f"{'circular' if rec.circular else 'linear'}, "
              f"{rec.gc * 100:.1f}% GC, {len(rec.features)} features")
        for f in rec.sorted_features():
            start, end = f.span
            mark = "  (wraps origin)" if f.wraps else ""
            arrow = "<-" if f.strand < 0 else "->"
            print(f"  {arrow} {start + 1:>6}-{end:<6} {f.type:<14} {f.name}{mark}")
        return 0

    if args.command == "digest":
        from .enzymes.digest import digest
        rec = registry.read(args.path)
        result = digest(rec, args.enzymes)
        print(result)
        for frag in sorted(result.fragments, key=lambda f: -len(f)):
            print(f"  {len(frag):>7,} bp  {frag.describe_ends()}")
        for site, verdict in result.blocked:
            print(f"  blocked: {site.enzyme.name} at {site.site_start + 1} "
                  f"-- {verdict.explanation}")
        return 0

    if args.command == "db":
        from .annotate.db import FeatureDB
        with FeatureDB() as database:
            if args.db_command == "harvest":
                from .annotate.harvest import harvest_paths
                for message in harvest_paths(database, args.paths, force=args.force):
                    print(" ", message)
                merged = database.consolidate()
                if merged:
                    print(f"  merged {len(merged)} duplicate name(s)")
            elif args.db_command == "fetch":
                from .annotate.fetch import fetch
                print(f"  {fetch(database, args.source)} entries from {args.source}")
            elif args.db_command == "consolidate":
                for keep, dropped in database.consolidate():
                    print(f"  {keep}  <- {', '.join(dropped)}")
            elif args.db_command == "search":
                for entry in database.search(args.text):
                    print(f"  {entry.name:<32} {entry.ftype:<14} "
                          f"{entry.length:>6} bp  [{entry.pack}]")
            else:
                stats = database.stats()
                print(f"  {stats['total']} entries from {stats['sources']} sources")
                for pack, n in sorted(stats["packs"].items()):
                    print(f"    {pack:<10} {n}")
                print(f"  {stats['path']}")
        return 0

    if args.command == "align":
        from pathlib import Path as _Path

        from .align.circular import align_circular
        from .align.reads import align_read, coverage, variants_from_reads
        from .align.variants import call_variants, summarise
        from .io import ab1
        from .io.fasta import read_reads

        rec = registry.read(args.reference)
        print(f"reference: {rec.name} ({len(rec):,} bp "
              f"{'circular' if rec.circular else 'linear'})")
        traces = []
        for item in args.results:
            path = _Path(item)
            suffix = path.suffix.lower()
            if suffix == ".ab1":
                traces.append(ab1.read(path))
                continue
            entries = read_reads(path)
            if suffix in (".fasta", ".fa") and len(entries) == 1:
                result = align_circular(rec.sequence, entries[0].sequence)
                variants = call_variants(result, reference_record=rec)
                verdict = summarise(result, variants, reference_record=rec)
                print(f"  {path.name}")
                print(f"    {verdict.status.upper():<11}"
                      f"{verdict.identity:.4%}  {verdict.headline}")
                if verdict.status != "structural":
                    for cluster in verdict.real_clusters:
                        print(f"      {cluster.describe()}")
                for note in verdict.notes:
                    print(f"      note: {note}")
            else:
                traces.extend(entries)

        if traces:
            alignments = [align_read(r, rec.sequence, circular=rec.circular)
                          for r in traces]
            report = coverage(alignments, rec)
            print(f"  {len(traces)} read(s): {report.placed} placed, "
                  f"mean depth {report.mean_depth:.1f}x, "
                  f"{report.uncovered_bp:,} bp uncovered")
            called = variants_from_reads(alignments, rec)
            if called:
                print(f"    {len(called)} difference(s) from the reference:")
                for variant in called[:10]:
                    effects = ", ".join(
                        c.description for c in variant.consequences[:2])
                    mark = " (likely artefact)" if variant.likely_artifact else ""
                    print(f"      {variant.label}{mark}"
                          f"{'  ' + effects if effects else ''}")
            else:
                print("    no difference from the reference in the covered part")
            for gap in report.gaps[:6]:
                where = ", ".join(gap.features[:4]) or "no annotated feature"
                print(f"    gap {gap.start:,}-{gap.end:,} ({gap.length:,} bp): {where}")
            for junction in report.uncovered_junctions[:6]:
                print(f"    junction NOT covered: {junction.left} | "
                      f"{junction.right} at {junction.position:,}")
        return 0

    if args.command == "assemble":
        from .assembly.gibson import MIN_HOMOLOGY, gibson
        from .assembly.ligation import Part, ligate
        from .enzymes.digest import digest as _digest

        records = [registry.read(p) for p in args.parts]
        parts = []
        for rec in records:
            if args.enzymes:
                cut = _digest(rec, args.enzymes, respect_methylation=True)
                pieces = [f for f in cut.fragments if not f.is_circular]
                for i, piece in enumerate(sorted(pieces, key=len, reverse=True)):
                    parts.append(Part(
                        f"{rec.name}#{i + 1}" if len(pieces) > 1 else rec.name,
                        piece.seq, features=piece.features,
                        origin=piece.left_cut.enzyme.name if piece.left_cut else "",
                    ))
            else:
                parts.append(Part.from_record(rec))

        print(f"{len(parts)} fragment(s):")
        for part in parts:
            print(f"  {len(part):>7,} bp  {part.name}  "
                  f"{part.left.kind}{part.left.bases} -> "
                  f"{part.right.kind}{part.right.bases}")

        if args.gibson:
            result = gibson(parts, min_homology=args.homology or MIN_HOMOLOGY)
            products, warnings, risks = result.circular, result.warnings, result.risks
        else:
            ligation = ligate(parts)
            products, warnings, risks = ligation.circular, ligation.warnings, []

        print(f"{len(products)} circular product(s):")
        for product in products:
            state = "transforms" if product.transforms else "will not transform"
            print(f"  {len(product):>7,} bp  {product.layout}  [{state}]")
            for junction in product.junctions:
                sites = (f" regenerates {', '.join(junction.regenerated)}"
                         if junction.regenerated else "")
                print(f"      {junction.upstream} | {junction.downstream} "
                      f"{junction.end.kind}{junction.end.bases} "
                      f"{junction.seal.value}{sites}")
            # Gibson has no junctions to list, only the homology each seam
            # rests on -- which is the thing worth checking before ordering.
            for overlap in product.overlaps:
                print(f"      {overlap.upstream} | {overlap.downstream} "
                      f"{overlap.length} bp shared"
                      + (f", Tm {overlap.tm:.0f}\u00b0C" if overlap.tm else ""))
        for risk in risks:
            print(f"  risk: {risk.detail}")
        for warning in warnings:
            print(f"  warning: {warning}")
        return 0

    if args.command == "annotate":
        from .annotate.db import FeatureDB
        from .annotate.matcher import TIER_DNA, TIER_PROTEIN, TIER_FUZZY, annotate
        rec = registry.read(args.path)
        tiers = (TIER_DNA, TIER_PROTEIN) if args.no_fuzzy else (
            TIER_DNA, TIER_PROTEIN, TIER_FUZZY)
        with FeatureDB() as database:
            found = annotate(rec, database, tiers=tiers)
        print(f"{rec.name}: {len(found)} features matched")
        for f in found:
            start, end = f.span
            tier = (f.detection or "").split(":")[-1]
            pct = "" if f.identity is None or f.identity >= 1 else f" {f.identity:.0%}"
            print(f"  {start + 1:>6}-{end:<6} {f.type:<13} {f.name}"
                  f"  [{tier}{pct}]")
        if args.out:
            rec.features = found
            registry.write(rec, args.out)
            print(f"  wrote {args.out}")
        return 0

    return 1


if __name__ == "__main__":
    sys.exit(main())
