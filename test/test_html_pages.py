"""
The index page and subset reports in a real browser: pagination with sorting and filtering, the loci of interest
controls across pages, the hidden repeat distribution, and the reports' population charts.

Pages are built from synthetic data by test/html_mockups.py with the pipeline's own scripts. Needs Playwright with
Google Chrome installed (channel 'chrome', no browser download), and network access for the pages' CDN scripts;
skipped without them.
"""

import json
from pathlib import Path

import pytest
from html_mockups import POPULATION, REPORT_LOCI, build_index, build_report

sync_api = pytest.importorskip('playwright.sync_api')

N_SGS = 120
ROWS = N_SGS * len(REPORT_LOCI)


@pytest.fixture(scope='module')
def browser():
    with sync_api.sync_playwright() as p:
        try:
            browser = p.chromium.launch(channel='chrome')
        except sync_api.Error as e:
            pytest.skip(f'Google Chrome not available: {e}')
        yield browser
        browser.close()


@pytest.fixture
def open_page(browser):
    """Open a file in a new page. Fails the test on any page error or console error."""
    pages = []

    def _open(path: Path):
        page = browser.new_page(viewport={'width': 1400, 'height': 1000})
        errors: list[str] = []
        page.on('pageerror', lambda e: errors.append(str(e)))
        page.on('console', lambda m: errors.append(m.text) if m.type == 'error' else None)
        try:
            page.goto(f'file://{path}', wait_until='networkidle')
        except sync_api.Error as e:
            pytest.skip(f'page could not load (offline?): {e}')
        if page.evaluate('typeof jQuery') == 'undefined':
            pytest.skip('CDN scripts did not load (offline?)')
        pages.append((page, errors))
        return page

    yield _open
    for page, errors in pages:
        assert errors == [], errors
        page.close()


@pytest.fixture(scope='module')
def index(tmp_path_factory):
    return build_index(tmp_path_factory.mktemp('index'), n_sgs=N_SGS)


def visible_samples(page) -> list[str]:
    return page.eval_on_selector_all(
        '#report-table tbody tr',
        'rows => rows.filter(r => r.offsetParent !== null).map(r => r.cells[0].textContent.trim())',
    )


def pager_text(page) -> str:
    return page.inner_text('.pagedisplay').strip()


def filter_column(page, column: int, text: str) -> None:
    page.fill(f'#report-table .tablesorter-filter-row td:nth-child({column + 1}) input', text)
    page.press(f'#report-table .tablesorter-filter-row td:nth-child({column + 1}) input', 'Enter')
    page.wait_for_timeout(400)


# ---- index: pagination, sorting, filtering ----


def test_first_page_of_25(open_page, index):
    page = open_page(index[0])
    rows = visible_samples(page)
    assert len(rows) == 25
    assert rows[0] == 'CPG2000'
    assert pager_text(page) == f'1 \u2013 25 of {ROWS} rows ({ROWS} total)'
    assert (
        page.eval_on_selector_all('#report-table tbody tr', 'rows => rows.length') == ROWS
    )  # others hidden, not removed


def test_next_last_and_page_size(open_page, index):
    page = open_page(index[0])
    page.click('.ts-pager .next')
    assert pager_text(page).startswith('26 \u2013 50 of')
    assert visible_samples(page)[0] == 'CPG2012'  # 2 rows per SG, sorted by sample

    page.click('.ts-pager .last')
    assert pager_text(page) == f'226 \u2013 {ROWS} of {ROWS} rows ({ROWS} total)'
    assert 'disabled' in page.get_attribute('.ts-pager .next', 'class')

    page.select_option('#pageSize', '100')
    assert len(visible_samples(page)) <= 100
    page.select_option('#pageSize', 'all')
    assert len(visible_samples(page)) == ROWS

    page.select_option('#pageSize', '25')
    page.select_option('#gotoPage', '3')
    assert pager_text(page).startswith('51 \u2013 75 of')


def test_sorting_covers_every_page(open_page, index):
    page = open_page(index[0])
    page.click('.ts-pager .next')
    page.click('#report-table thead th:nth-child(1)')  # sample: ascending -> descending
    page.wait_for_timeout(300)
    rows = visible_samples(page)
    assert rows[0] == f'CPG{2000 + N_SGS - 1}'  # the last SG overall, not just the last on one page
    assert pager_text(page).startswith('1 \u2013 25 of')  # a sort returns to the first page
    assert len(rows) == 25

    page.click('#report-table thead th:nth-child(7)')  # date ascending
    page.wait_for_timeout(300)
    dates = page.eval_on_selector_all(
        '#report-table tbody tr',
        'rows => rows.filter(r => r.offsetParent !== null).map(r => r.cells[6].textContent.trim())',
    )
    assert dates == sorted(dates)
    assert dates[0] == '2026/11/01'


def test_text_filter_finds_rows_on_any_page(open_page, index):
    page = open_page(index[0])
    filter_column(page, 0, f'CPG{2000 + N_SGS - 1}')  # on the last page unfiltered
    assert visible_samples(page) == [f'CPG{2000 + N_SGS - 1}'] * 2
    assert pager_text(page) == f'1 \u2013 2 of 2 rows ({ROWS} total)'

    filter_column(page, 0, '')
    assert pager_text(page) == f'1 \u2013 25 of {ROWS} rows ({ROWS} total)'


def test_affected_select_filters_across_pages(open_page, index):
    """Affected Status has tablesorter's own select (filter_functions), built from the column's values."""
    page = open_page(index[0])
    select = '#report-table .tablesorter-filter-row select[data-column="4"]'
    page.wait_for_selector(select)
    options = page.eval_on_selector_all(f'{select} option', 'os => os.map(o => o.textContent.trim())')
    assert set(options) == {'', 'Affected', 'Unaffected', 'Unknown'}

    def statuses():
        return set(
            page.eval_on_selector_all(
                '#report-table tbody tr',
                'rows => rows.filter(r => r.offsetParent !== null).map(r => r.cells[4].textContent.trim())',
            )
        )

    page.select_option(select, label='Affected')
    page.wait_for_timeout(400)
    affected = sum(1 for n in range(N_SGS) if n % 3 == 1) * len(REPORT_LOCI)
    assert pager_text(page) == f'1 \u2013 25 of {affected} rows ({ROWS} total)'
    assert statuses() == {'Affected'}
    page.click('.ts-pager .last')
    assert statuses() == {'Affected'}

    page.select_option(select, value='')
    page.wait_for_timeout(400)
    assert pager_text(page) == f'1 \u2013 25 of {ROWS} rows ({ROWS} total)'


def test_filter_and_sort_together(open_page, index):
    page = open_page(index[0])
    filter_column(page, 5, 'Paediatric')
    assert pager_text(page) == f'1 \u2013 25 of {N_SGS} rows ({ROWS} total)'
    page.click('#report-table thead th:nth-child(1)')
    page.wait_for_timeout(300)
    rows = visible_samples(page)
    assert rows == [f'CPG{2000 + N_SGS - 1 - n}' for n in range(25)]


# ---- index: loci of interest across pages ----


def test_loci_controls_reach_every_page(open_page, index):
    page = open_page(index[0])
    page.click('#toggleLociColumn')
    assert page.is_visible('#toggleBlurBtn')
    page.once('dialog', lambda d: d.accept())
    page.click('#toggleBlurBtn')
    revealed = page.eval_on_selector_all(
        '.loci-cell', 'cells => cells.filter(c => c.classList.contains("revealed")).length'
    )
    assert revealed == ROWS  # hidden pages too

    # the locus filter counts tags on every page
    page.wait_for_selector('#locusFilterContainer:not(.d-none)')
    labels = page.eval_on_selector_all('#locusFilterDropdown label', 'ls => ls.map(l => l.textContent)')
    fmr1 = sum(1 for n in range(N_SGS) if n % 17 == 0) * len(REPORT_LOCI)
    assert f'FMR1 ({fmr1})' in labels

    # a clicked cell on page 2 toggles
    page.once('dialog', lambda d: d.accept())
    page.click('#toggleBlurBtn')  # re-blur
    page.click('.ts-pager .next')
    page.locator('#report-table tbody tr:visible .loci-cell').first.click()
    assert page.eval_on_selector_all('.loci-cell.revealed', 'cells => cells.length') == 1


# ---- index: repeat distribution ----


def test_distribution_hidden_then_blurred_then_revealed(open_page, index):
    page = open_page(index[0])
    assert page.is_visible('#toggleDistribution')
    assert not page.is_visible('#distributionCard')

    page.click('#toggleDistribution')
    assert page.is_visible('#distributionCard')
    assert page.inner_text('#toggleDistribution').strip() == 'Hide Repeat Distribution'
    wrap_class = page.get_attribute('#distChartWrap', 'class')
    assert 'revealed' not in wrap_class
    assert page.eval_on_selector('#distChart', 'e => getComputedStyle(e).filter').startswith('blur')
    assert page.is_visible('.dist-blur-label')

    page.click('#distChartWrap')
    page.wait_for_timeout(500)  # the blur fades out over 0.3s
    assert page.eval_on_selector('#distChart', 'e => getComputedStyle(e).filter') == 'none'
    assert not page.is_visible('.dist-blur-label')

    # hiding re-blurs
    page.click('#toggleDistribution')
    page.click('#toggleDistribution')
    assert 'revealed' not in page.get_attribute('#distChartWrap', 'class')


def test_distribution_chart_matches_the_data(open_page, index):
    page = open_page(index[0])
    state = index[1]
    page.click('#toggleDistribution')
    loci = page.eval_on_selector_all('#distLocus option', 'os => os.map(o => o.value)')
    assert loci == sorted({locus for loci in REPORT_LOCI.values() for locus in loci})

    page.select_option('#distLocus', 'FMR1')
    repeats = sorted({r for record in state['records'].values() for r in record['alleles']['FMR1']})
    bars = page.eval_on_selector_all('#distChart .dist-bar', 'bs => bs.map(b => Number(b.dataset.repeats))')
    assert bars == repeats
    assert page.inner_text('#distCaption').startswith(f'{2 * N_SGS} alleles from {N_SGS} samples')

    # 1000G 'All' is ticked to start; each ticked population adds a line in its own colour, unticking removes it.
    # A row of toggles per source: 1000 Genomes, then gnomAD
    toggles = '#distOverlays .population-toggle'
    assert page.eval_on_selector_all(toggles, 'bs => bs.map(b => b.value)') == [
        'All',
        'AFR',
        'AMR',
        'EAS',
        'EUR',
        'SAS',
        *[
            'gnomAD:All',
            'gnomAD:AFR',
            'gnomAD:AMR',
            'gnomAD:ASJ',
            'gnomAD:EAS',
            'gnomAD:FIN',
            'gnomAD:MID',
            'gnomAD:NFE',
            'gnomAD:SAS',
        ],
    ]
    assert page.eval_on_selector_all('#distOverlays .population-source', 'ss => ss.map(s => s.dataset.source)') == [
        '1000G',
        'gnomAD',
    ]
    assert overlay_lines(page.locator('#distChart')) == {'1000G All populations': '#000000'}
    page.check(f'{toggles}[value=EUR]')
    page.check(f'{toggles}[value=AFR]')
    assert overlay_lines(page.locator('#distChart')) == {
        '1000G All populations': '#000000',
        '1000G African': '#E69F00',
        '1000G European': '#0072B2',
    }
    legend = page.inner_text('#distLegend')
    assert all(name in legend for name in ['This dataset', '1000G All populations', '1000G African', '1000G European'])
    assert 'East Asian' not in legend
    page.uncheck(f'{toggles}[value=All]')
    assert set(overlay_lines(page.locator('#distChart'))) == {'1000G African', '1000G European'}

    # gnomAD's lines are dashed, in the colour of the same ancestry group in 1000 Genomes (NFE takes EUR's)
    page.check(f'{toggles}[value="gnomAD:NFE"]')
    page.check(f'{toggles}[value="gnomAD:FIN"]')
    assert overlay_lines(page.locator('#distChart')) == {
        '1000G African': '#E69F00',
        '1000G European': '#0072B2',
        'gnomAD Non-Finnish European': '#0072B2',
        'gnomAD Finnish': '#882255',
    }
    dashes = dict(
        page.locator('#distChart .dist-overlay').evaluate_all(
            'ps => ps.map(p => [p.dataset.label, p.getAttribute("stroke-dasharray")])'
        )
    )
    assert dashes == {
        '1000G African': None,
        '1000G European': None,
        'gnomAD Non-Finnish European': '6,3',
        'gnomAD Finnish': '6,3',
    }
    assert 'gnomAD Finnish' in page.inner_text('#distLegend')
    page.uncheck(f'{toggles}[value="gnomAD:NFE"]')
    page.uncheck(f'{toggles}[value="gnomAD:FIN"]')

    # FMR1's ranges are shaded
    for name in ['normal', 'intermediate', 'pathogenic']:
        assert page.locator(f'#distChart .range-{name}').count() == 1

    # switching locus redraws, keeping the overlay choice
    page.select_option('#distLocus', 'ATXN7')
    atxn7 = sorted({r for record in state['records'].values() for r in record['alleles']['ATXN7']})
    assert page.eval_on_selector_all('#distChart .dist-bar', 'bs => bs.map(b => Number(b.dataset.repeats))') == atxn7
    assert page.eval_on_selector_all(f'{toggles}:checked', 'bs => bs.map(b => b.value)') == ['AFR', 'EUR']
    assert set(overlay_lines(page.locator('#distChart'))) == {'1000G African', '1000G European'}


def test_distribution_counts_samples_without_allele_data(open_page, tmp_path):
    page = open_page(build_index(tmp_path, n_sgs=30, with_alleles=10)[0])
    page.click('#toggleDistribution')
    assert page.inner_text('#distCaption').endswith('10 of 30 samples in this index have allele data')


def test_no_allele_data_hides_the_distribution(open_page, tmp_path):
    page = open_page(build_index(tmp_path, n_sgs=30, with_alleles=0)[0])
    assert not page.is_visible('#toggleDistribution')
    assert len(visible_samples(page)) == 25  # the rest of the page still works


# ---- subset report: population distribution ----


def test_report_population_chart_per_locus(open_page, tmp_path):
    html = build_report(tmp_path)
    page = open_page(html)
    data = json.loads((tmp_path / 'CPG1001.stripy.json').read_text())
    population = json.loads(POPULATION.read_text())

    sections = page.eval_on_selector_all('.population-distribution', 'ss => ss.map(s => s.dataset.locus)')
    assert sections == REPORT_LOCI['paediatric']

    page.locator('[id^=row_FMR1_]').click()
    page.wait_for_timeout(600)
    section = page.locator('.population-distribution[data-locus=FMR1]')
    assert section.is_visible()

    fmr1 = next(r['FMR1'] for r in data['GenotypingResults'] if 'FMR1' in r)
    sample_repeats = sorted(a['Repeats'] for a in fmr1['Alleles'])
    markers = sorted(
        int(m) for m in section.locator('.dist-marker').evaluate_all('ms => ms.map(m => m.dataset.repeats)')
    )
    assert markers == sample_repeats
    assert sample_repeats[1] >= population['loci']['FMR1']['diseases'][0]['pathogenic']  # the expansion is marked

    assert chart_bars(section) == [str(r) for r in population['loci']['FMR1']['populations']['All']['repeats']]
    total = sum(population['loci']['FMR1']['populations']['All']['counts'])
    assert section.locator('.population-caption').inner_text().startswith(f'{total} alleles in 1000G All populations')

    # 1000G 'All' is the bars; the other reference populations are lines to tick, none to start
    toggles = section.locator('.population-toggle')
    assert toggles.evaluate_all('bs => bs.map(b => b.value)') == [
        'AFR',
        'AMR',
        'EAS',
        'EUR',
        'SAS',
        *[
            'gnomAD:All',
            'gnomAD:AFR',
            'gnomAD:AMR',
            'gnomAD:ASJ',
            'gnomAD:EAS',
            'gnomAD:FIN',
            'gnomAD:MID',
            'gnomAD:NFE',
            'gnomAD:SAS',
        ],
    ]
    assert overlay_lines(section) == {}
    section.locator('.population-toggle[value=EAS]').check()
    section.locator('.population-toggle[value=SAS]').check()
    assert overlay_lines(section) == {'1000G East Asian': '#CC79A7', '1000G South Asian': '#56B4E9'}
    assert chart_bars(section) == [str(r) for r in population['loci']['FMR1']['populations']['All']['repeats']]
    eas = population['loci']['FMR1']['populations']['EAS']['repeats']
    assert section.locator('.dist-overlay-group[data-label="1000G East Asian"] circle').count() == len(eas)
    legend = section.locator('.population-legend').inner_text()
    assert '1000G East Asian' in legend and '1000G South Asian' in legend and 'African' not in legend
    section.locator('.population-toggle[value=EAS]').uncheck()
    assert overlay_lines(section) == {'1000G South Asian': '#56B4E9'}
    # gnomAD's FMR1 distribution, from the population data, as a dashed line
    section.locator('.population-toggle[value="gnomAD:All"]').check()
    gnomad = population['loci']['FMR1']['populations']['gnomAD:All']['repeats']
    assert section.locator('.dist-overlay-group[data-label="gnomAD All populations"] circle').count() <= len(gnomad)
    assert (
        section.locator('.dist-overlay[data-label="gnomAD All populations"]').get_attribute('stroke-dasharray') == '6,3'
    )
    section.locator('.population-toggle[value="gnomAD:All"]').uncheck()
    # each card's toggles are its own
    assert page.locator('.population-distribution[data-locus=ATXN7] .population-toggle:checked').count() == 0


def test_report_equal_alleles_share_one_marker(open_page, tmp_path):
    html = build_report(tmp_path)
    data = json.loads((tmp_path / 'CPG1001.stripy.json').read_text())
    page = open_page(html)
    for result in data['GenotypingResults']:
        ((locus, details),) = result.items()
        if locus not in REPORT_LOCI['paediatric']:
            continue
        repeats = [a['Repeats'] for a in details['Alleles']]
        count = page.locator(f'.population-distribution[data-locus="{locus}"] .dist-marker').count()
        assert count == len(set(repeats)), locus


def overlay_lines(container) -> dict[str, str]:
    """{population name: line colour} for the overlay lines drawn in a chart."""
    return dict(
        container.locator('.dist-overlay').evaluate_all(
            'ps => ps.map(p => [p.dataset.label, p.getAttribute("stroke")])'
        )
    )


def chart_bars(section) -> list[str]:
    return section.locator('.dist-bar').evaluate_all('bs => bs.map(b => b.dataset.repeats)')


def test_report_long_tail_is_folded_and_far_points_pinned(open_page, tmp_path):
    """FXN's population runs to 236 repeats: the axis fits the bulk, the tail is one 'N+' bar, and a far allele and
    the far cutoff are pinned to the right edge rather than stretching the chart."""
    page = open_page(build_report(tmp_path, big_alleles={'FXN': 800}))
    population = json.loads(POPULATION.read_text())['loci']['FXN']['populations']['All']
    section = page.locator('.population-distribution[data-locus=FXN]')

    bars = chart_bars(section)
    assert bars[-1].endswith('+')  # the folded tail
    assert int(bars[-1][:-1]) < 60
    counts = section.locator('.dist-bar').evaluate_all('bs => bs.map(b => Number(b.dataset.count))')
    assert sum(counts) == sum(population['counts'])  # every allele is in a bar

    off = section.locator('.dist-marker-offscale')
    assert off.count() == 1
    assert off.get_attribute('data-repeats') == '800'
    svg = section.locator('svg').inner_html()
    assert 'Allele 2 800 \u2192' in svg
    assert 'Pathogenic \u2265 70 \u2192' in svg

    # the bars are wide enough to read: the axis isn't stretched over 800 repeats
    width = float(section.locator('.dist-bar').first.get_attribute('width'))
    assert width > 8


def test_report_near_cutoff_and_expansion_stay_on_the_axis(open_page, tmp_path):
    page = open_page(build_report(tmp_path))
    section = page.locator('.population-distribution[data-locus=FMR1]')
    assert section.locator('.dist-marker-offscale').count() == 0
    assert section.locator('.range-pathogenic').count() == 1
    assert section.locator('.range-intermediate').count() == 1
    assert 'Pathogenic \u2265' not in section.locator('svg').inner_html()


def test_report_chart_sits_above_the_read_image(open_page, tmp_path):
    """With ExpansionHunter/REViewer images in every card, each population chart comes before its card's image."""
    page = open_page(build_report(tmp_path, svg_flag=0))
    order = page.eval_on_selector_all(
        '[id^=collapse_]',
        """cards => cards.map(card => {
            const kids = [...card.children];
            const chart = kids.findIndex(k => k.classList.contains('population-distribution'));
            const image = kids.findIndex(k => k.querySelector && k.querySelector('.locusSVG'));
            return [chart, image, card.querySelectorAll('.svg-image').length];
        })""",
    )
    assert len(order) == len(REPORT_LOCI['paediatric'])
    for chart, image, images in order:
        assert images == 1
        assert 0 <= chart < image
    # the image still opens full size on click, as STRipy's page does
    page.locator('[id^=row_FMR1_]').click()
    page.wait_for_timeout(500)
    with page.context.expect_page() as popup:
        page.locator('[id^=collapse_FMR1_] .svg-image').click()
    popup.value.close()


def test_report_without_population_has_no_charts(open_page, tmp_path):
    page = open_page(build_report(tmp_path, population=False))
    assert page.locator('.population-distribution').count() == 0
    assert page.locator('[id^=row_FMR1_]').count() == 1  # STRipy's own page still renders


def test_report_all_overlays_share_the_folded_axis(open_page, tmp_path):
    """FXN with every reference population ticked: the lines fold their tails into the same 'N+' slot as the bars."""
    page = open_page(build_report(tmp_path))
    page.locator('[id^=row_FXN_]').click()
    page.wait_for_timeout(600)
    section = page.locator('.population-distribution[data-locus=FXN]')
    for box in section.locator('.population-toggle').all():
        box.check()
    assert len(overlay_lines(section)) == 14  # 5 from 1000 Genomes, 9 from gnomAD
    overflow = chart_bars(section)[-1]
    assert overflow.endswith('+')
    population = json.loads(POPULATION.read_text())['loci']['FXN']['populations']
    folded_at = int(overflow[:-1])
    for name, key in [('1000G African', 'AFR'), ('1000G European', 'EUR'), ('gnomAD African', 'gnomAD:AFR')]:
        tips = section.locator(f'.dist-overlay-group[data-label="{name}"] circle title').evaluate_all(
            'ts => ts.map(t => t.textContent)'
        )
        if max(population[key]['repeats']) >= folded_at:
            assert tips[-1].startswith(f'{name}: {folded_at}+ repeats')
        assert all(int(t.split(': ')[1].split(' ')[0].rstrip('+')) <= folded_at for t in tips)


def test_report_overlapping_ranges_shade_intermediate_over_normal(open_page, tmp_path):
    """ATXN7's catalog normal range (4-35) overlaps its intermediate range (28-35): normal stops where it starts."""
    page = open_page(build_report(tmp_path))
    section = page.locator('.population-distribution[data-locus=ATXN7]')
    normal = section.locator('.range-normal').evaluate(
        'r => [Number(r.getAttribute("x")), Number(r.getAttribute("width"))]'
    )
    intermediate = section.locator('.range-intermediate').evaluate('r => Number(r.getAttribute("x"))')
    assert normal[0] + normal[1] <= intermediate + 0.5
