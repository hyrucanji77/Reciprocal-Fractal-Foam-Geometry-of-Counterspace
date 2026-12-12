"""Merge the final manuscripts and resolve document-local link namespaces."""
from pathlib import Path
from io import BytesIO
from collections import Counter
import re
import json
import fitz
from pypdf import PdfReader
WORKS = [
    ('companion', 'reciprocal_fractal_foam_core_companion_FINAL_AMENDED_V9B', 'Geometry companion — Reciprocal Fractal-Foam Geometry of Counterspace'),
    ('methods', 'TCGS_conservative_discrete_source_to_readout_FINAL_AMENDED_V9B', 'Methods — Conservative Discrete Source-to-Readout Maps in Four Dimensions'),
    ('arithmetic', 'reciprocal_fractal_foam_arithmetic_supplement', 'Arithmetic supplement — Primitive-Scale and Spectral Readouts'),
    ('supplement2', 'TCGS_periodic_feedback_bifurcation_supplement', 'Supplement II — Periodic Scalar Feedback, Local Bifurcations, and Lattice-Conditioned Patterns'),
    ('vortex', 'Quantized_Vortex_Filaments', 'Vortex paper — Quantized Vortex Filaments as Sections of a Reciprocal Two-Current'),
    ('note', 'Finite_Slab_Response', 'Verification note — Finite-Slab Response of a Coupled Space–Time Finite-Volume Scheme'),
]


def build_volume(pdf_bytes, output, record=None):
    docs = [fitz.open(stream=data, filetype="pdf") for data in pdf_bytes]
    readers = [PdfReader(BytesIO(data)) for data in pdf_bytes]
    names = [r.named_destinations for r in readers]
    page_starts = []
    standalone_names = [s + ".pdf" for _, s, _ in WORKS]
    merged = fitz.open()
    for doc in docs:
        page_starts.append(len(merged))
        merged.insert_pdf(doc, links=False, annots=True)

    def dest_info(doc_index, name):
        dest = names[doc_index][name]
        page_no = page_starts[doc_index] + readers[doc_index].get_destination_page_number(dest)
        assert str(dest.typ) == "/XYZ", dest
        tail = BytesIO()
        for element in dest.dest_array[1:]:
            element.write_to_stream(tail)
            tail.write(b" ")
        pdf_array = f"[{merged.page_xref(page_no)} 0 R {tail.getvalue().decode('ascii')}]"
        point = fitz.Point(float(dest.left), float(dest.top)) * merged[page_no].transformation_matrix
        return page_no, point, pdf_array

    def bookmark(level, title, index, point):
        return [level, title, index+1, {"kind":fitz.LINK_GOTO, "page":index, "to":point, "zoom":0}]

    toc, expected = [], []
    link_counts = Counter()
    for idx, (info, doc, start) in enumerate(zip(WORKS, docs, page_starts)):
        toc.append(bookmark(1, info[2], start, fitz.Point(35,32)))
        for level, title, local_page_no, details in doc.get_toc(simple=False):
            label = details["nameddest"]
            target, point, unused = dest_info(idx, label)
            assert target == start + local_page_no - 1
            if title.startswith("Circulation and scale transfer on a vortex-punctured Shadow"):
                title = "Appendix B — "+title
            if title.startswith("Circulation cochains and conservative filament transfer"):
                title = "Appendix G — "+title
            toc.append(bookmark(level+1,title,target,point))
            if idx == 0 and label == "subsection.B.1":
                phrase = "A degree-two realization of filament vorticity"
                matches = [(p.number,r) for p in doc for r in p.search_for(phrase)]
                assert len(matches) == 1, matches
                matched, rect = matches[0]
                toc.append(bookmark(level+2,phrase,start+matched,fitz.Point(rect.x0,rect.y0-6)))
        for page in doc:
            targets, new_annots = [], []
            for link in page.get_links():
                old = doc.xref_object(link["xref"])
                assert not re.search(r"\d+ \d+ R\b",old)
                new_xref = merged.get_new_xref()
                merged.update_object(new_xref,old)
                if link["kind"] == fitz.LINK_URI:
                    targets.append(("url",link["uri"],link["from"]))
                    link_counts["external_URI"] += 1
                elif link["kind"] in (fitz.LINK_NAMED,fitz.LINK_LAUNCH):
                    target_doc = idx
                    if link["kind"] == fitz.LINK_LAUNCH:
                        filename, separator, key = link["file"].partition("#nameddest=")
                        assert separator and filename in standalone_names, link
                        target_doc = standalone_names.index(filename)
                        link_counts["cross_document"] += 1
                    else:
                        key = link["nameddest"]
                        link_counts["same_document"] += 1
                    pos, point, array = dest_info(target_doc,key)
                    merged.xref_set_key(new_xref,"A",f"<< /S /GoTo /D {array} >>")
                    targets.append(("go",(pos,point),link["from"]))
                else:
                    raise ValueError(f"Unsupported PDF link: {link}")
                new_annots.append(new_xref)
            if new_annots:
                merged.xref_set_key(merged.page_xref(start+page.number),"Annots","["+" ".join(f"{x} 0 R" for x in new_annots)+"]")
            expected.append(targets)

    merged.set_toc(toc,collapse=1)
    merged.set_metadata({"title":"TCGS–SEQUENTION geometry and quantized vortices — V10.16 complete reading copy",
                         "author":"Henry Arellano-Peña","subject":"Geometry, quantized vortices, and finite-slab response",
                         "keywords":"TCGS-SEQUENTION, Counterspace, conservative discretization, causal response, vorticity"})
    merged.xref_set_key(merged.pdf_catalog(),"PageMode","/UseOutlines")
    output.parent.mkdir(parents=True,exist_ok=True)
    merged.save(output,garbage=3,deflate=True,no_new_id=True)
    merged.close()
    with fitz.open(output) as built:
        assert len(built)==sum(map(len,docs))==len(expected)
        resolved=built.get_toc(simple=False)
        assert len(toc)==len(resolved)
        assert [v[2]-1 for v in resolved if v[0]==1]==page_starts
        for current,intended in zip(resolved,toc):
            assert current[:3] == intended[:3]
            assert current[3]["kind"]==fitz.LINK_GOTO and current[3]["page"]==intended[3]["page"]
            assert abs(current[3]["to"]-intended[3]["to"]) < .05
        for page,targets in zip(built,expected):
            actual=page.get_links()
            assert len(actual)==len(targets)
            for link,(kind,target,rect) in zip(actual,targets):
                assert link["from"]==rect
                if kind=="url":
                    assert link["kind"]==fitz.LINK_URI and link["uri"]==target
                else:
                    pos,point=target
                    assert link["kind"]==fitz.LINK_GOTO and link["page"]==pos and abs(link["to"]-point)<.05
        for source,start in zip(docs,page_starts):
            for p in source:
                q=built[start+p.number]
                assert p.get_text()==q.get_text()
                thumbnail=fitz.Matrix(.35,.35)
                assert p.get_pixmap(matrix=thumbnail).samples==q.get_pixmap(matrix=thumbnail).samples
        report={"pages":len(built),"works":[{"work":w[0],"start_page":i+1,"pages":len(d),"end_page":i+len(d)} for w,i,d in zip(WORKS,page_starts,docs)],"bookmarks_validated":len(toc),"links_verified":dict(link_counts),"match_every_page_text":True,"match_every_page_render":True}
    for d in docs:
        d.close()
    if record:
        record.write_text(json.dumps(report,indent=2,ensure_ascii=False)+"\n")
    return report
