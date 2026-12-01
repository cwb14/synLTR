"""The genome browser of a genotype run (`synltr view`): one page that a web browser opens from disk, with no
server and no internet, and that browses every locus of loci.tsv along any genome's chromosomes.

read    loci.tsv streamed into compact arrays (codes, not text), with each genome's sequence names and lengths
pack    the data files: numeric columns in a gzip container, wrapped as one line of JavaScript each
tracks  extra feature tracks (GFF3, BED, bedGraph) in one genome's coordinates
build   the command: the run's arrays cut into per-genome, per-chromosome data files, and the page around them
assets  the page itself: template.html, viewer.css, core.js (data, layout and drawing; also run by the tests under
        Node) and ui.js (the browser's side: events, panels, export)
"""
