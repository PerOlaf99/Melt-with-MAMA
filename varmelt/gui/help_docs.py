"""User-facing Help text for the MeltScope GUI (CTCE fragment design).

Shown from Help → User manual.  Keep wording practical for wet-lab users
designing amplicons for cycling temperature capillary electrophoresis.
"""

MANUAL_TITLE = "MeltScope — User manual"

MANUAL_HTML = """
<html><body style="font-family: sans-serif; font-size: 12px;">
<h2>MeltScope — User manual</h2>
<p style="color:#666; font-size:11px;">
Variant melting profile design &mdash; PCR primer design + predicted melt maps
for <b>CTCE</b> (cycling temperature capillary electrophoresis) assays.
</p>
<p>
This application designs PCR fragments and predicts <b>variant melting profiles</b>
for <b>CTCE</b> (cycling temperature capillary electrophoresis) and related
melt-shape methods. It is a design and comparison workbench, not a commercial
HRM analysis package.
</p>
<p>Two assay types can be designed (<b>Design</b> menu):</p>
<ul>
<li><b>Fragment design (CTCE)</b> &mdash; two primers around the variant and a
    GC clamp; wildtype and mutant fragments are separated by their melting
    behaviour in cycling temperature capillary electrophoresis.  Finds
    <i>any</i> variant in the fragment.</li>
<li><b>MAMA assay design</b> &mdash; three primers (wildtype, mutant and a
    common primer) for <i>one known</i> variant; each allele-specific primer
    only extends on its own allele (section&nbsp;4).</li>
</ul>
<p>New to MAMA?  Start with <b>Examples &rarr; MAMA: BRAF V600E, with
explanation</b>.</p>

<p><b>Contents:</b> <a href="#workflow">1. Typical workflow</a> &middot; <a href="#list">2. The amplicon list</a> &middot; <a href="#fragment">3. Fragment design (CTCE)</a> &middot; <a href="#mama">4. MAMA assay design</a> &middot; <a href="#tiling">5. Tiling-walk of a long template</a> &middot; <a href="#chart">6. Reading the melt chart</a> &middot; <a href="#peaks">7. Predicted CTCE peaks</a> &middot; <a href="#score">8. Score (0–100)</a> &middot; <a href="#examples">9. Examples</a> &middot; <a href="#files">10. Files and keyboard shortcuts</a> &middot; <a href="#refs">11. Background and references</a></p>
<h3><a name="workflow"></a>1. Typical workflow</h3>
<ol>
<li>Add a sequence with <b>+ sequence</b> or a wildtype/mutant pair with
    <b>+ wt/mut</b> (left panel), or design from an rsID or genomic position
    with <b>Design &rarr; Fragment design (CTCE)…</b> or <b>Design &rarr;
    MAMA assay design…</b>.</li>
<li>Tick amplicons in the list to overlay their melt maps on the chart.
    Rows are numbered <b>1, 2, 3, …</b> — the same # starts each row of the
    primer table on the right. Type in the <i>filter amplicons</i> box to
    show only matching names (e.g. <code>chr14:99183681</code>); select a
    list row to highlight its table row, or double-click a table row to jump
    to its amplicon in the list.</li>
<li>Adjust <b>Na+</b> and clamp if needed; the map recomputes automatically.</li>
<li>Compare solid (reference) vs dashed (variant) curves; prefer pairs with a
    clear temperature separation and a clean slope after the GC clamp.</li>
<li><b>Settings → Primer design settings…</b> changes the DNA-diagnostic
    parameters: the Primer3 annealing-Tm range (optimal / min / max Tx),
    primer length, salt concentration, and the app-wide defaults for Na+
    and the fragment-length ranges for CTCE and MAMA. The next design / tiling run uses them.</li>
<li><b>Export</b> primers (<b>File &rarr; Export primers (CSV)…</b> or
    <b>Save CSV…</b> above the primer table) or the chart image
    (<b>File &rarr; Export chart image…</b>) for the lab notebook / oligo order.
    <b>File → Save sequences…</b> saves the DNA sequences of ticked amplicons
    as FASTA, TSV, or CSV — one file per run, suitable for downstream primer
    design or alignment tools.</li>
</ol>

<h3><a name="list"></a>2. The amplicon list</h3>
<ul>
<li><b>Tick</b> an amplicon to draw it on the chart; the number in front of
    each name is also used in the primer table and the chart legend.
    <i>Click</i> a row to select it (Ctrl/Shift+click selects several).</li>
<li><b>+ sequence</b> / <b>+ wt/mut</b> &mdash; add a single sequence, or a
    wildtype and mutant version of the same fragment, with the GC clamp side
    you choose.  The clamp is a 5&prime; tail of the primer that carries it:
    a 3&prime; clamp sits on the reverse primer (ordered as clamp + primer),
    so the fragment's top strand ends with the clamp's reverse complement,
    as PCR makes it; the melting maps use that sequence.</li>
<li><b>Edit…</b> changes the selected amplicon (e.g. a base or the clamp
    side); <b>Duplicate</b> copies it, so you can try a variation and keep the
    original; <b>Delete</b> removes it; <b>Clear</b> removes all amplicons
    at once &mdash; there is no undo, so save the project first if you may
    need them again.</li>
<li><b>Sort by Ticked</b> moves the ticked amplicons to the top.</li>
<li><b>Save Ticked</b> writes the <i>ticked</i> amplicons to a JSON file;
    <b>Save as Sub-project</b> writes the <i>selected</i> (highlighted) rows
    as a new project file &mdash; handy for passing a short list to a
    colleague or keeping the final assays apart from the trials.</li>
<li>Right-click a row for the same actions (Edit, Duplicate, Rename,
    Delete).  The <i>filter amplicons</i> box above the list shows only names
    containing the text you type.</li>
</ul>

<h3><a name="fragment"></a>3. Fragment design (CTCE)</h3>
<ul>
<li>Enter one variant per line: <code>rs113488022</code> or
    <code>chr7:140753336 A>T</code> (hg38; the same BRAF V600E is
    <code>chr7:140453136 A>T</code> on hg19).  Positions are 1-based, as
    in dbSNP, UCSC and VCF; an rsID is placed at dbSNP's position on the
    chosen build.  The reference base you give is checked against the
    genome, so a wrong build or an off-by-one position is reported instead of
    melting the wrong base.</li>
<li>Choose genome build, then <b>Design</b>. Candidates appear in a table.
    The build box accepts any assembly UCSC hosts (hg38, hg19, mm39, rn6,
    danRer11, …); rsIDs work on human builds only, so use coordinates for
    other species.  <b>Set build hg19</b> is a shortcut for lists called
    against GRCh37.</li>
<li><b>Import variant list…</b> reads variants from a spreadsheet
    (.ods / .xlsx), a text table (.csv / .tsv / .txt) or a .vcf into the
    variant box; columns such as CHROM/POS/REF/ALT are recognised.</li>
<li><b>Fragment length (bp)</b>, e.g. <code>150 &ndash; 250</code>: the
    range for the physical fragment, i.e. amplicon <i>plus</i> the 42-bp GC
    clamp (CTCE separates best on short fragments).  The shortest amplicon
    searched is 70&nbsp;bp, so fragments are at least 112&nbsp;bp.  The default
    range comes from Settings.  Up to 1000&nbsp;bp can be asked for; enough
    genomic sequence is fetched around the variant automatically.  Above
    300&nbsp;bp a note reminds you that CTCE separates best on fragments up to
    about 250&nbsp;bp (long fragments usually have several melting domains),
    and long designs take longer to compute.</li>
<li><b>Δarea</b> and ΔTm are taken from the clamped fragment (amplicon plus
    GC clamp), the same curves the main window draws, so a candidate keeps its
    numbers after <b>Add</b>.</li>
<li><b>Sort</b> by clicking column headers (Score, Fragment length, Δarea, Variant/chr, …).
    Numeric columns sort by value, not by text.</li>
<li><b>Multi-select</b>: Ctrl+click to toggle rows, Shift+click for a range,
    then <b>Add selected</b>. Double-click adds one row.</li>
<li><b>Add best of each variant</b> keeps the highest-scoring candidate per variant.</li>
<li><b>Save candidates…</b> stores the whole candidate table (with its genome
    build and settings) as a <code>.candidates.json</code> file;
    <b>Load candidates…</b> brings it back later without re-running the
    design.  A file saved in the MAMA window only opens in the MAMA window,
    and vice versa.</li>
<li>The annealing-Tm targets found by Primer3 come from <b>Settings →
    Primer design settings…</b>: optimal / min / max Tx (defaults
    60 / 46 / 67 °C, loosened so AT-rich regions still find binding sites),
    primer length and salt. The score rewards candidate pairs whose primer Tm
    sits in that range.</li>
</ul>

<h3><a name="mama"></a>4. MAMA assay design</h3>
<p>
<b>Design &rarr; MAMA assay design…</b> (Ctrl+M) designs, for each variant,
a <b>WT primer</b> and a <b>MUT primer</b> that end on the variant, plus one
<b>common primer</b> on the other side.  Two PCR reactions are run per
sample: WT&nbsp;+&nbsp;common and MUT&nbsp;+&nbsp;common.
</p>
<ul>
<li><b>Point mutations</b> follow Cha, Zarbl, Keohavong &amp; Thilly (1992):
    each allele-specific primer has its allele's base at the 3&prime; end and
    one deliberate mismatch at the penultimate (&minus;2) base.  On its own
    allele the primer has one mismatch and is extended; on the other allele
    it has two consecutive 3&prime; mismatches and is blocked.  Both primers
    share the &minus;2 mismatch and differ only at the last base; no third
    mismatch is added.</li>
<li><b>Deletions</b> (and insertions): the WT and MUT primers share their
    5&prime; start.  The WT primer's 3&prime; end lies 3&ndash;5&nbsp;bp
    <i>inside</i> the deleted stretch, so it cannot prime on the mutant; the
    MUT primer spans the deletion junction and ends 3&ndash;5&nbsp;bp
    <i>beyond</i> it, so it only primes where the two flanks are joined.
    Their 3&prime; ends differ at three or more bases, and the WT and MUT
    products differ in length.  Variants written VCF-style
    (<code>ACATTG&gt;A</code>) are counted from the base after the shared
    anchor base.</li>
<li><b>Fragment length (bp)</b>: the range for the PCR products as the
    capillary sees them, genomic amplicon <i>plus</i> the labelling tail
    when it is ON.  It applies to both the WT and the MUT product, which differ
    in length for deletions and insertions.  The default range comes from
    Settings; long products (e.g. 500&nbsp;bp) work, and enough sequence
    is fetched around the variant automatically.</li>
<li><b>Labelling tail</b> (ON/OFF button): when ON, the common primer gets a
    5&prime; tail.  Add a fluorescent primer with the tail's sequence to the
    PCR: once the tail has been copied into the product it primes there and
    labels the product, so one labelled oligo serves every assay.  OFF gives
    a plain common primer.</li>
<li><b>In-silico PCR</b> runs on the reference (wildtype) genome and is
    compared with what the assay should give: deletion/insertion
    WT&nbsp;1&nbsp;/&nbsp;MUT&nbsp;0 products, point mutation
    WT&nbsp;0&nbsp;/&nbsp;MUT&nbsp;0.  The allele-specific primers must match
    at their last two 3&prime; bases, so the deliberate &minus;2 mismatch
    counts as blocking.  Any other result is marked &#9888; and costs
    40&nbsp;score points; hover over the <i>In-silico PCR</i> cell for
    details.</li>
<li>The table lists one row per primer set ([WT] and [MUT]) with product
    length, variant type, in-silico result, Tm of the allele-specific and
    common primer, orientation and tail.  <b>Add selected</b> puts the assay
    in the project; the primer table then shows both sets.  Import variant
    list, Set build hg19 and Save / Load candidates work as in fragment
    design (section&nbsp;3).</li>
<li>MAMA specificity depends strongly on PCR conditions.  In the original
    paper a two-step cycle and added glycerol improved discrimination, and the
    authors noted that optimal conditions may differ between sequences:
    titrate the annealing temperature with wildtype-only and mutant controls,
    and use the wildtype-only signal in the MUT reaction as the assay
    background.</li>
</ul>

<h3><a name="tiling"></a>5. Tiling-walk of a long template</h3>
<p>
<b>Design → Fragment tiling…</b> (Ctrl+T) covers a long DNA template with
overlapping amplicons — paste the sequence or fetch a GenBank accession
(only ACGT is accepted; FASTA headers are skipped, and any IUPAC ambiguity
codes in a fetched record are resolved to a canonical base and counted).
Each fragment is a 120–200 bp amplicon (GC clamp included) whose hot-spot
melt peak stays at or under the <b>Max melt temp</b> cap: warmer template
windows are cut shorter, monotonic with temperature.
</p>
<ul>
<li><b>Primer rule (default)</b> — consecutive fragments share the
    primer-protection overlap, so a 1-200 bp fragment is followed by one
    starting at 159 (159-179 forward / 339-359 reverse).  Every fragment's
    20-nt primer annealing sites then lie inside a <em>neighbour</em>
    amplicon, so a mutation in a primer site is still amplified — and
    detected — by the neighbouring PCR, never lost between fragments.</li>
<li><b>Circular DNA</b> — tick this for mitochondrial / chloroplast genomes.
    The walk continues across the origin: the last fragment(s) wrap past
    base 1 (the table shows a high start with a small folded end, flagged
    <b>wraps origin</b>) and the seam overlaps like every interior pair, so
    base 1 is covered twice like any other position.</li>
<li><b>Add all</b> (or shift-click rows and <b>Add selected</b>) drops the
    fragments into the project as ordinary amplicons, melt-computed and
    ready to overlay on the chart; a batch is added on a background thread
    with a progress bar so the window stays responsive. The walk is long, so
    use the <i>filter amplicons</i> box or the shared # to find a given
    fragment (see §1).</li>
<li><b>Save CSV…</b> writes the tiling report (start, end, length incl.
    clamp, peak Tm, GC %, flag, template sequence); the wrap fragment's end
    is shown folded back onto the circle.</li>
</ul>

<h3><a name="chart"></a>6. Reading the melt chart</h3>
<ul>
<li><b>Solid line</b> — reference (wildtype) local Tm along the fragment.</li>
<li><b>Dashed red</b> — variant allele on the same physical layout.</li>
<li><b>Grey region</b> — optional GC clamp oligo (not part of the genomic amplicon).</li>
<li><b>Deletions and insertions</b>: wildtype and mutant are drawn as the
    continuous fragments the PCR produces, each from its own base&nbsp;1.  With
    a 3&prime; clamp the shorter fragment is moved right as a whole, so the two
    GC clamps lie on top of each other; with a 5&prime; clamp both clamps start
    at base&nbsp;1.</li>
<li><b>Legend</b> (selector beside the zoom buttons): <i>Inside</i> (top
    right of the plot), <i>Outside</i> (in a margin right of the plot, so no
    curve is covered) or <i>Hidden</i>.  Each legend line starts with the
    amplicon's number in the list, followed by a short label (variant, fragment
    length, clamp side); long alleles are shortened to <code>del23</code>,
    <code>ins8</code>.  The choice is remembered.</li>
<li>Zoom: mouse wheel or + / − ; pan: Shift or middle-drag; drag a box to zoom;
    double-click or Reset to show all.</li>
</ul>

<h3><a name="peaks"></a>7. Predicted CTCE peaks</h3>
<p>
For a wt/mut pair the info panel adds a line such as
<i>Predicted CTCE peaks: 1 G/G &middot; 2 A/A &middot; 3 G&middot;T &middot;
4 A&middot;C</i>: the four species a heterozygous sample (or a re-annealed
wt + mutant mix) gives in CTCE, in predicted elution order.
</p>
<ul>
<li><b>What is predicted</b> &mdash; the <b>order and identity</b> of the
    peaks.  The more stable duplex runs first: the homoduplex with the higher
    Tm at the variant base is Homo1, and of the two heteroduplexes the G&middot;T
    (or G&middot;A) one comes first.  In the 27 fragments of Ekstr&oslash;m,
    Bj&oslash;rheim &amp; Thilly 2007 this heteroduplex order was right in
    27/27.</li>
<li><b>What is not predicted</b> &mdash; the <b>spacing in minutes</b>.  Across
    fragments the observed gaps do not follow the calculated &Delta;Tm; the
    median observed pattern, Homo1 &rarr; last heteroduplex, is
    <b>0 / 0.27 / 0.82 / 1</b> (27 fragments, 2007; 0 / 0.19 / 0.78 / 1 in
    the 2006 set) and is the better guide.  The pattern also moves with the
    run temperature.</li>
<li><b>Model</b> &mdash; MeltScope's melting model on the clamped fragment;
    in a heteroduplex the two stacks beside the mismatch are the geometric
    mean of the homoduplex stacks with a mismatch penalty per mismatch type
    fitted on KRAS exon 1 CTCE data (Bj&oslash;rheim et al. 2003):
    G&middot;A 2.61, G&middot;T 3.21, G&middot;G 3.53, A&middot;C 3.75,
    C&middot;T 4.25, C&middot;C 4.68 kcal/mol.  A&middot;A and T&middot;T
    (A&harr;T SNPs) have no data and use a placeholder.</li>
<li><b>Heteroduplex curves</b> &mdash; tick <b>Heteroduplexes</b> above the
    melt chart to draw, for each plotted wt/mut pair, the melting maps of its
    two heteroduplexes (same model, same fragment) in the pair's colour:
    dotted = the heteroduplex predicted to elute first, dash-dot = the
    second.  The legend names them (<i>het G&middot;T (peak 3)</i>) and adds
    the predicted CTCE order.  To keep the chart readable the box works with
    one or two plotted pairs only: with three or more it is greyed out (the
    tooltip says why) and the curves disappear; the tick is kept, so they
    come back when you untick pairs.  Single sequences, MAMA items and
    indels get no heteroduplex curves.</li>
<li><b>Simulated CE</b> &mdash; draw (tick) a wt/mut pair with a
    single-base change and press <b>Simulated CE&hellip;</b> (beside Heteroduplexes; also
    Design &rarr; Simulated CE of the selected pair&hellip;, Ctrl+E) to see the
    electropherogram the assay should give, before primers are ordered.
    <b>The simulation is an approximation, not a measurement.</b>  The order
    of the peaks is computed from melting and their sizes from mass action,
    but the times come from a simple two-state run model (Ekstr&oslash;m,
    Warren &amp; Thilly, <i>Electrophoresis</i> 2012;33:1162) fitted on three
    fragments: BRAF exon 15 (Hinselwood, Abrahamsen &amp; Ekstr&oslash;m,
    <i>Electrophoresis</i> 2005;26:2553), BRCA1 rs799923 run at 17
    temperatures (Ekstr&oslash;m, Bj&oslash;rheim &amp; Thilly, <i>BMC
    Genet</i> 2007;8:54) and GSTP1 rs1695 (OY plate T9, unpublished).  A real
    fragment can differ by minutes; across the 24 fragments of the 2007
    study the gap between the heteroduplexes was 0.82&ndash;2 times the
    computed one.  Peak shape, primer and noise are typical, not your
    assay's.  Full references in section 11.  Use it to judge the pattern to expect,
    and check it on a real run.  The window and the chart (also a saved
    image) say so.
    The window simulates the pair drawn in the melt chart: with
    several pairs drawn it takes the highlighted one if that is drawn, else
    it asks which; only when no pair is drawn does it take the highlighted
    list item.  The window's header names the variant (base and change), so
    you can check it is the pair you are looking at.
    <ul>
    <li><b>What is predicted:</b> which four peaks there are and their order
        (from melting, as above), and how much of each there is.  The amounts
        are mass action for random re-annealing of the strands after the last
        PCR denaturation: a mutant strand finds a mutant partner with
        probability <i>f</i> (the mutant fraction), so the mutant homoduplex
        is <i>f</i>&sup2;, the wildtype homoduplex (1&minus;<i>f</i>)&sup2; and
        each heteroduplex <i>f</i>(1&minus;<i>f</i>).  A rare allele is forced
        into heteroduplexes: at 5&nbsp;% mutant its homoduplex is only
        0.25&nbsp;%, each heteroduplex 4.75&nbsp;%, so a low-level mutant shows
        in its heteroduplexes.</li>
    <li><b>Scale:</b> fixed, the four peaks always add up to 40: a 50/50
        sample has four peaks of 10, a 95/5 sample 36.1 / 0.1 / 1.9 / 1.9.
        The scale does not follow the tallest peak, so moving the fraction
        shows the major peak shrink as the others grow.  Peaks have the CE
        shape: a sharp front (the sample stacks at injection) and a tail
        behind.</li>
    <li><b>Spacing</b> (box beside the slider): the three <i>Run model</i>
        choices, the default, give elution times in minutes.  Each duplex is
        slowed by the share of its melting domain that is open at the run
        temperature, from its Tm at the variant base relative to the wild
        type.  The model is fitted on three real CTCE fragments together: BRAF exon
        15 with the 3&prime; clamp (Hinselwood, Abrahamsen &amp;
        Ekstr&oslash;m, <i>Electrophoresis</i> 2005, Fig. 3: wild type
        32.2&nbsp;min, D594G mutant homoduplex 31.8, its heteroduplexes 35.0
        and 35.5, V600E mutant homoduplex 32.4) and GSTP1 rs1695 with the
        5&prime; clamp (OY plate T9, medians of 42 heterozygotes: G/G 21.90,
        A/A 22.78, G&middot;T 24.64, A&middot;C 25.55&nbsp;min), and BRCA1
        rs799923 T&gt;C run at 17 mean temperatures from 41.5 to
        57.5&nbsp;&deg;C (Ekstr&oslash;m, Bj&oslash;rheim &amp; Thilly,
        <i>BMC Genetics</i> 2007, Fig. 3B: seconds from peak 1 to peaks 2, 3
        and 4).  How the duplexes respond to melting is shared; each run has
        its own time scale and run temperature, so the three <i>Run
        model</i> choices show the same prediction in the minutes of each
        run.  It gives back the BRAF and T9 times with an rms of
        0.12&nbsp;min (worst 0.17) and the BRCA1 series up to 51.5&nbsp;&deg;C
        with an rms of 23&nbsp;s.  The slider is the <b>Run temperature</b>
        against the chosen run (&plusmn;12&nbsp;&deg;C).  The BRCA1 series
        backs the way it moves: the peaks start to separate about
        6&nbsp;&deg;C below the wild type's Tm, are furthest apart about
        1.3&nbsp;&deg;C below it (BRAF and T9 were run some 2.5&nbsp;&deg;C
        colder than that), and close again above.  Two things it does not
        follow: in BRCA1 the model puts the homoduplexes up to 116&nbsp;s
        apart against 85 measured (and the last heteroduplex 255 against
        285), so homoduplex gaps may be drawn about a third too wide; and
        more than about 2.7&nbsp;&deg;C above the wild type's Tm the
        measured gaps levelled off at about a third of their maximum instead
        of closing, which the window notes.  <b>Cycling &plusmn;</b> sets how
        far the temperature cycles either side of the run temperature (each
        preset starts at its own: BRCA1 &plusmn;1.5&nbsp;&deg;C; BRAF and T9
        were fitted as if constant).  The chamber ramps linearly up and down
        (0.14 / 0.06&nbsp;&deg;C/s, Ekstr&oslash;m, Warren &amp; Thilly,
        <i>Electrophoresis</i> 2012), so a duplex is slowed for the share of
        the cycle spent above its Tm, and the gap between two duplexes grows
        with the time the temperature spends between their Tm values.  A
        narrow cycle separates strongly near the right temperature, and the
        least stable duplex leaves the main peak first; a wide sweep covers
        every fragment's Tm, so the gaps follow &Delta;Tm whatever the
        fragment, but are smaller.  BRCA1 was run both ways (20&nbsp;min of
        cycling): the 47&ndash;59&nbsp;&deg;C sweep kept 50&ndash;56&nbsp;% of
        the 47&ndash;50&nbsp;&deg;C gaps, and the model, with nothing refitted,
        gives 46&ndash;55&nbsp;%.  The gap between the two heteroduplexes
        comes from the computed &Delta;Tm and may be off for a given
        fragment: across 24 published fragments the measured gap was
        0.8&ndash;2 times the computed one (no general bias), and the window
        says so.  <b>Heteroduplex gap &times;</b> spreads the two
        heteroduplexes apart in Tm by that factor: computed, they are often
        only 0.4&ndash;0.5&nbsp;&deg;C apart and leave the main peak almost
        together.  BRCA1's gap in the wide sweep was 2.4 times the computed
        one, and with &times;2.4 (its preset) the least stable heteroduplex
        leaves the main peak first, the other follows, then the mutant
        homoduplex, as in the measured series (BRAF and T9 start at
        &times;1).  Three fragments are
        not many: for other fragments read the pattern (homoduplexes close,
        heteroduplexes minutes later), not the exact minutes.
        Heteroduplexes of A&harr;T SNPs (no A&middot;A / T&middot;T mismatch
        data) come out at one time and too late.
        <i>From melting (linear in &Delta;Tm)</i> places each peak in
        proportion to its drop in Tm from the first peak, and <i>Typical
        observed layout</i> draws the median spacing of published fragments
        (0 / 0.27 / 0.82 / 1); both are relative elution, and the slider is
        then the <b>Separation</b> (0&nbsp;% = one peak).</li>
    <li><b>Mutant fraction</b> slider (0&ndash;100&nbsp;%, starts at
        50&nbsp;%; the buttons jump to 50, 25, 10, 5 and 1&nbsp;%).</li>
    <li><b>Separation</b> slider: 100&nbsp;% = the typical spacing inside the
        temperature window; towards 0&nbsp;% every duplex runs as one peak,
        as when the run is too cold or too hot.</li>
    <li><b>Detection limit</b> (0.3&nbsp;% by default, the level of the BRAF
        CTCE paper: 0.31 / 0.26 / 0.1&nbsp;% for V600E / V600D / D594G):
        peaks with a smaller share are marked &ldquo;below limit&rdquo;; the
        dashed line is the height of a peak at the limit at normal injection,
        and <b>Noise</b> is scaled so it stands three noise spreads high.
        <b>Injection</b>: <i>Normal</i> (10&nbsp;kV for 15&nbsp;s) or
        <i>Double</i> (30&nbsp;s), which loads twice the sample: every peak
        twice as tall on the same noise, so half the share is seen (in the
        paper V600R's heteroduplexes were clearly seen at 0.24&nbsp;% only with
        double injection).  Below about 0.1&nbsp;% allele share the window
        notes that Taq errors and sampling set the practical limit however
        much is injected.  <b>Primer peak</b> adds the free labelled primer
        left after PCR.  In the three-primer system it is the 42-nt 6-FAM
        GC-clamp oligo, the same molecule in every assay, so it runs at about
        the same time in every fragment of a run and does not move with
        temperature.  A two-primer design (KRAS exon 1: a labelled 60-mer
        carrying the clamp and a 20-mer reverse primer) has a different
        labelled primer and position.  If the PCR used up the primer there is
        no primer peak at all; free FAM label or a labelled primer-dimer may
        show instead.  Its position, 81&nbsp;% of the run's unmelted time
        T0, is from Ekstr&oslash;m, Warren &amp; Thilly 2012 (Fig. 2: residual
        42-mer primer at about 17&nbsp;min against about 21&nbsp;min for the
        annealed fragments); the OY T9 traces show no consistent early peak,
        maybe because the primer was used up.  <b>Height zoom</b> magnifies small
        heteroduplexes beside a large wildtype peak.  <b>Taq stutter / +A</b>
        (on by default) adds the two satellites every real peak has, measured
        on OY rs1695 plate T9 for homo- and heteroduplexes alike: a shoulder
        of 15&nbsp;% 6 scans behind and a satellite of about 13&nbsp;% 23 scans
        behind (one scan is 1/105&nbsp;min).  The peak shape itself is
        measured there too: about 3 scans from 10&nbsp;% to the top, 2 back
        down to half. <b>Single-strand peak</b> a small
        peak that does not move with temperature.  It is drawn as a broader,
        symmetric (normal) peak without the sharp front and tail of the
        duplexes: single strands do not melt and re-anneal like the
        duplexes, and their arrival is a spread of chances &mdash; a few take
        a long way through the capillary, a few nearly the straight line,
        most entangle a little.</li>
    <li>The table lists each peak with its Tm at the variant base and its
        share; <b>Save image&hellip;</b>, <b>Save trace CSV&hellip;</b> and
        <b>Copy table</b> keep the result.  Indels and tandem changes have no
        heteroduplex model and are refused.</li>
    </ul></li>
<li><b>Simulated CE of three alleles</b> &mdash; select a wt/mut pair and
    press <b>3 alleles&hellip;</b> (beside Simulated CE&hellip;; also Design
    &rarr; Simulated CE of three alleles&hellip;, Ctrl+Shift+E).  Choose the
    second variant: another pair in the project with the same wild type
    (e.g. the two BRAF examples, V600E and D594G) or type a base position and
    a new base.  A sample with three alleles gives nine duplexes: three
    homoduplexes and, for each pair of alleles, two heteroduplexes (either
    allele on top).
    <ul>
    <li><b>Amounts</b>: mass action over three alleles, a duplex of allele
        <i>i</i> on allele <i>j</i> has share
        f<sub>i</sub>&middot;f<sub>j</sub>; the nine peaks add up to 40.  One
        slider per variant, the wild type is the rest; pushing one variant up
        makes the other give way.  Buttons: a third each, 50/25/25, 80/10/10,
        90/5/5, 98/1/1.  At 90/5/5 the two variant homoduplexes and the
        variant&times;variant heteroduplexes are 0.25&nbsp;% each: a rare
        variant shows only in its heteroduplexes with the wild type.</li>
    <li><b>Positions</b>: when the two variants are at different bases, the
        heteroduplexes between them carry two mismatches (labelled e.g.
        G&middot;T + T&middot;T) and are the least stable.  Each duplex is
        placed by its Tm change from the wild type at the variant base where
        that change is largest (the <i>Site</i> column), then by the run model
        or the melting spacing (the typical layout is for four peaks only).
        Two variants on neighbouring bases (a tandem mismatch) are refused;
        two at the same base (a tri-allelic SNV) are fine.</li>
    <li>Warnings: species within 0.1&nbsp;&deg;C of each other may
        co-migrate; variants in different melting domains make the
        double-mismatch heteroduplexes the least certain; A&middot;A /
        T&middot;T mismatches have no data.</li>
    </ul></li>
<li><b>Published mismatch parameters</b> &mdash; the command line can use
    the SantaLucia-lab nearest-neighbour mismatch stacks instead of the KRAS
    fit (<code>--mismatch-params santalucia-nn</code>): context-dependent and
    with values for A&middot;A / T&middot;T, but on the CTCE data they did
    not predict the peak positions better, so the GUI uses the KRAS fit.</li>
<li><b>Conventions</b> &mdash; <code>G/G</code> is a homoduplex of the G
    allele; <code>G&middot;T</code> is a heteroduplex with G on the top strand
    (the forward-primer strand as pasted) and T on the bottom strand.</li>
<li><b>Warnings</b> &mdash; shown in orange: the variant is not in the
    lowest-melting domain (such fragments fitted worst), the two homoduplexes
    are within 0.1 &deg;C (may co-migrate), A&harr;T SNP placeholder, or an
    indel (homoduplex order only; heteroduplexes not modelled).</li>
<li>The same prediction is available headless for other programs (e.g.
    Limoncello): <code>python -m varmelt.peaks --amplicon SEQ --pos N --alt B
    --json</code>, or <code>--wt/--mut</code>, or <code>--rsid RS --fwd
    PRIMER --rev PRIMER --genome hg38</code>.</li>
</ul>

<h4>What the heteroduplex curves are, and their limitations</h4>
<p>
A heteroduplex is one wildtype strand paired with one mutant strand: at the
variant base the two strands do not pair (a mismatch such as G&middot;T), so
the duplex is less stable than either homoduplex and melts at a lower
temperature around the variant.  In CTCE the less stable a duplex is in the
domain that melts during the run, the longer it is held back, so a
heterozygote gives four peaks: the two homoduplexes, then the two
heteroduplexes.  The dotted / dash-dot curves are the calculated melting maps
of those two heteroduplexes.  Read them with these limits in mind:
</p>
<ul>
<li><b>Order, not spacing.</b>  The curves rank the four species (which
    homoduplex is more stable, which heteroduplex is the G&middot;T or
    G&middot;A one and runs first).  That order was right in every tested
    case: 27/27 fragments (Ekstr&oslash;m, Bj&oslash;rheim &amp; Thilly 2007)
    and 12/12 KRAS exon 1 mutants (strand-labelled heteroduplexes, Per's
    2001&ndash;02 data).  How far apart the peaks run does <b>not</b> follow
    the calculated &Delta;Tm from one fragment to the next; use the typical
    pattern 0 / 0.27 / 0.82 / 1 as the expectation.</li>
<li><b>One penalty per mismatch type.</b>  The default (kras-fit) gives every
    G&middot;T the same penalty, whatever its neighbours.  The neighbours do
    matter: in KRAS the G&middot;A heteroduplex ran at 98&ndash;138 scans from
    the homoduplexes for one codon position and 213&ndash;242 for another.
    The published context-dependent values (<code>santalucia-nn</code>) catch
    part of this but did not predict the positions better.</li>
<li><b>Fitted on one sequence.</b>  The penalties come from KRAS codon 12/13
    (one sequence context).  A&middot;A and T&middot;T (A&harr;T SNPs) have no
    CTCE data: kras-fit uses a placeholder (flagged); santalucia-nn has
    published values.</li>
<li><b>Tested on a second gene.</b>  On BRAF exon 15 (Hinselwood,
    Abrahamsen &amp; Ekstr&oslash;m 2005; four mutants, 3&prime; clamp) the
    homoduplex order was right in 4/4, including D594G's mutant running
    before wildtype, and the four mutants' homoduplex shifts were linear in
    the calculated &Delta;Tm (r&nbsp;=&nbsp;0.9999) &mdash; linear
    <i>within</i> one fragment, not between fragments.  The heteroduplexes
    ran later than that line predicts, and the homoduplex gap was much
    smaller (0.02&ndash;0.14 of the span) than the typical 0.27.  The paper
    does not say which heteroduplex peak is which mismatch, so the
    G&middot;T-first rule was not tested there.</li>
<li><b>A&harr;T SNPs (e.g. BRAF V600E).</b>  The two heteroduplexes
    (A&middot;A and T&middot;T) get the same placeholder penalty and their
    curves coincide; santalucia-nn separates them by only ~0.05 &deg;C.
    The order of these peaks cannot be predicted yet: identify them with a
    known sample.</li>
<li><b>Single-base substitutions only.</b>  Two or more adjacent changes
    (e.g. BRAF V600D, c.1799_1800TG&gt;AT, and V600R) and indels give no
    heteroduplex curves; only the homoduplex order is given (right for
    V600D and V600R).  In BRAF their heteroduplexes ran after all the
    single-base ones.</li>
<li><b>Comparing different mutations.</b>  Which mutation's heteroduplexes
    run later is not given by the &Delta;Tm at the variant base: on a sloped
    fragment a site that melts at a higher temperature can still be retained
    longer.  (In BRAF, V600E's heteroduplexes ran before D594G's although the
    site &Delta;Tm says the opposite.)</li>
<li><b>Equilibrium melting vs a moving, cycling gel.</b>  The maps are
    equilibrium melting in Na<sup>+</sup> only.  CTCE runs in urea (about
    21 &deg;C lower), with the temperature cycling, so a peak's position also
    depends on the run temperature (the pattern shifts by about 0.05 of the
    span per &deg;C) and on how fast melted molecules move; even fully melted
    forms still separate a little.  The curves tell you where each duplex
    melts, not where it will elute.</li>
<li><b>Check against a known sample.</b>  Before naming bands by allele in a
    new assay, confirm the predicted order with a well of known
    genotype.</li>
</ul>

<h3><a name="score"></a>8. Score (0–100)</h3>
<p>
Dip-free shape, resolvable WT/mut difference, primer Tm near optimum,
short fragment, and dbSNP-free 3′ ends. Higher is better for CTCE-oriented design;
always inspect the overlay before ordering oligos.
</p>
<p>
MAMA score: melting difference, a bonus for deletions, &ge;3 differing
3&prime; bases (deletions) or the &minus;2 mismatch (point mutations), primer
Tm in range and a short product; &minus;40 when the in-silico PCR does not
give the expected products.
</p>

<h3><a name="examples"></a>9. Examples</h3>
<ul>
<li><b>BRAF 127 bp flat vs sloped</b> &mdash; the same amplicon with the GC
    clamp on either end: a flat melting plateau versus a clean slope.</li>
<li><b>BRAF V600E wt/mut pair</b> and <b>BRAF silent T-&gt;A</b> &mdash; the
    same T&gt;A change shifts the melting map at codon 600 but is invisible
    at base 28: whether a mutation can be seen depends on where it lies in the
    fragment.</li>
<li><b>BRAF exon 15 CTCE assay (2005): V600E + D594G heteroduplexes</b>
    &mdash; the fragment and 3&prime; clamp of Hinselwood, Abrahamsen &amp;
    Ekstr&oslash;m 2005 with two of its mutants as pairs, and
    <b>Heteroduplexes</b> ticked.  D594G: the mutant homoduplex is the more
    stable one and runs before wildtype, then the G&middot;T and A&middot;C
    heteroduplexes.  V600E is an A&harr;T change: its two heteroduplex curves
    coincide (no A&middot;A / T&middot;T data), although in the paper they
    ran 0.34 min apart.  Observed patterns (wildtype, mutant, het, het):
    V600E 0 / 0.06 / 0.84 / 1, D594G 0 / 0.14 / 0.79 / 1.</li>
<li><b>MAMA: BRAF V600E, with explanation</b> &mdash; designs the MAMA assay
    for V600E on the same amplicon, adds it to the project and explains the
    primers, the 3&prime;-end mismatches on wildtype and mutant DNA, how to
    read the two reactions and the in-silico check.</li>
</ul>

<h3><a name="files"></a>10. Files and keyboard shortcuts</h3>
<table cellpadding="3">
<tr><td>Project</td><td><code>*.varmelt.json</code></td>
    <td>File &rarr; New / Open… / Save / Save As…</td></tr>
<tr><td>Ticked amplicons / sub-project</td><td><code>*.json</code></td>
    <td>Save Ticked, Save as Sub-project (also in the File menu)</td></tr>
<tr><td>Design candidates</td><td><code>*.candidates.json</code></td>
    <td>Save / Load candidates in the design windows</td></tr>
<tr><td>Primer table</td><td><code>*.csv</code></td>
    <td>File &rarr; Export primers (CSV)…, or Copy / Save CSV… above the
    table</td></tr>
<tr><td>Sequences</td><td>FASTA / TSV / CSV</td>
    <td>File &rarr; Save sequences… (ticked amplicons)</td></tr>
<tr><td>Chart</td><td><code>*.png</code></td>
    <td>File &rarr; Export chart image…</td></tr>
</table>
<p>
<b>Shortcuts:</b> Ctrl+N new, Ctrl+O open, Ctrl+S save, Ctrl+Shift+S save as,
Ctrl+D fragment design, Ctrl+M MAMA design, Ctrl+T fragment tiling,
F1 this manual, Ctrl+Q quit.
</p>

<h3><a name="refs"></a>11. Background and references</h3>
<p>
CTCE was developed by Per Olaf Ekstr&oslash;m and colleagues at the Norwegian
Radium Hospital (Oslo University Hospital) with William G. Thilly (MIT).
The capillary temperature is cycled during electrophoresis, so wildtype and
mutant fragments are separated by their different melting without first
optimising a separation temperature for each sequence.  The fragment needs a
single low-melting domain next to a high-melting GC clamp &mdash; which is what
the melt maps in MeltScope are for.
</p>
<ul>
<li>Ekstr&oslash;m PO, Bj&oslash;rheim J, Thilly WG. Technology to accelerate
    pangenomic scanning for unknown point mutations in exonic sequences:
    cycling temperature capillary electrophoresis (CTCE). <i>BMC Genet</i>
    2007;8:54. doi:10.1186/1471-2156-8-54</li>
<li>Bj&oslash;rheim J et al. 2003, KRAS exon 1 mutants by CTCE &mdash;
    source of the heteroduplex mismatch penalties (predicted CTCE peaks).
    Ekstr&oslash;m PO, Bj&oslash;rheim J 2006 (sieving matrices; 4-peak
    positions of 22 fragments) &mdash; the 2006 spacing pattern.</li>
<li>Ekstr&oslash;m PO, Warren DJ, Thilly WG. Separation principles of cycling
    temperature capillary electrophoresis. <i>Electrophoresis</i> 2012;33:1162.
    doi:10.1002/elps.201100550</li>
<li>Ekstr&oslash;m PO, Khrapko K, Li-Sucholeiki XC, Hunter IW, Thilly WG.
    Analysis of mutational spectra by denaturing capillary electrophoresis.
    <i>Nat Protoc</i> 2008;3:1153&ndash;1166. doi:10.1038/nprot.2008.79</li>
<li>Hinselwood DC, Abrahamsen TW, Ekstr&oslash;m PO. BRAF mutation detection
    and identification by cycling temperature capillary electrophoresis.
    <i>Electrophoresis</i> 2005;26:2553&ndash;2561.</li>
<li>Ekstr&oslash;m PO, Nakken S, Johansen M, Hovig E. Automated amplicon
    design suitable for analysis of DNA variants by melting techniques.
    <i>BMC Res Notes</i> 2015;8:667. doi:10.1186/s13104-015-1624-8 &mdash;
    the Variant Melting Profile tool that MeltScope re-implements.</li>
<li>Cha RS, Zarbl H, Keohavong P, Thilly WG. Mismatch amplification mutation
    assay (MAMA): application to the c-H-ras gene. <i>PCR Methods Appl</i>
    1992;2:14&ndash;20. doi:10.1101/gr.2.1.14 (PMID 1490171)</li>
</ul>

<p style="color:#555;">
For basecalling of MegaBACE electropherograms after CTCE, use a separate
trace analysis tool (e.g. Limoncello Scorer); this GUI focuses on fragment design.
</p>
</body></html>
"""

ABOUT_HTML = """
<html><body style="font-family: sans-serif;">
<h3>MeltScope</h3>
<p>Assay design for <b>CTCE</b> (cycling temperature capillary
electrophoresis) fragments and <b>MAMA</b> (mismatch amplification mutation
assay) primer sets, with predicted melting maps.</p>
<p>A standalone Python re-implementation of the Variant Melting Profile tool
(Ekstr&oslash;m, Nakken, Johansen &amp; Hovig, <i>BMC Res Notes</i>
2015;8:667); melting core: Blossey&ndash;Carlon / DNAMelting port.  MAMA
design follows Cha, Zarbl, Keohavong &amp; Thilly, <i>PCR Methods Appl</i>
1992.</p>
<p>See Help &rarr; User manual (F1), section 10, for background and
references.</p>
</body></html>
"""
