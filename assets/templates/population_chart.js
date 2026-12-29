/*
 * Repeat-length distribution charts, shared by the subset reports and the index page. Plain SVG, no libraries.
 *
 * populationChartSVG(options) returns an SVG string:
 *   bars:      [{repeats, count}] the main distribution (a population's, or the dataset's), drawn as % of its total
 *   overlays:  [{label, colour, dash, points: [{repeats, count}]}] optional further distributions, each drawn as a
 *              line in its colour over the bars (% of its own total), dashed if `dash`, e.g. reference populations
 *   markers:   [{repeats, label}] optional vertical lines, e.g. the sample's alleles
 *   diseases:  [{symbol, normal: [min, max], intermediate: [min, max] | null, pathogenic}] the catalog's ranges, the
 *              first disease's shaded behind the bars
 *   barLabel:  the bars' name, for tooltips and the legend
 *
 * POPULATIONS: the reference populations, each with a fixed colour so a population looks the same on every chart:
 * 1000 Genomes (STRipy's catalog) as solid lines, gnomAD as dashed lines. An ancestry group in both sources shares a
 * colour (Okabe-Ito, colour-blind safe; gnomAD NFE takes 1000 Genomes EUR's); gnomAD-only groups take Tol's muted
 * colours. The population JSON keys gnomAD's populations 'gnomAD:<group>'.
 */
(function (global) {
  'use strict';

  var SOURCES = [
    {key: '1000G', name: '1000 Genomes', dash: false},
    {key: 'gnomAD', name: 'gnomAD', dash: true},
  ];

  var POPULATIONS = [
    {key: 'All', source: '1000G', name: 'All populations', colour: '#000000'},
    {key: 'AFR', source: '1000G', name: 'African', colour: '#E69F00'},
    {key: 'AMR', source: '1000G', name: 'American', colour: '#009E73'},
    {key: 'EAS', source: '1000G', name: 'East Asian', colour: '#CC79A7'},
    {key: 'EUR', source: '1000G', name: 'European', colour: '#0072B2'},
    {key: 'SAS', source: '1000G', name: 'South Asian', colour: '#56B4E9'},
    {key: 'gnomAD:All', source: 'gnomAD', name: 'All populations', colour: '#000000'},
    {key: 'gnomAD:AFR', source: 'gnomAD', name: 'African', colour: '#E69F00'},
    {key: 'gnomAD:AMR', source: 'gnomAD', name: 'American', colour: '#009E73'},
    {key: 'gnomAD:ASJ', source: 'gnomAD', name: 'Ashkenazi Jewish', colour: '#999933'},
    {key: 'gnomAD:EAS', source: 'gnomAD', name: 'East Asian', colour: '#CC79A7'},
    {key: 'gnomAD:FIN', source: 'gnomAD', name: 'Finnish', colour: '#882255'},
    {key: 'gnomAD:MID', source: 'gnomAD', name: 'Middle Eastern', colour: '#44AA99'},
    {key: 'gnomAD:NFE', source: 'gnomAD', name: 'Non-Finnish European', colour: '#0072B2'},
    {key: 'gnomAD:SAS', source: 'gnomAD', name: 'South Asian', colour: '#56B4E9'},
  ];

  function sourceOf(population) {
    return SOURCES.find(function (s) { return s.key === population.source; });
  }

  // a population's name on charts and legends, with its source: '1000G African', 'gnomAD Finnish'
  function populationLabel(population) {
    return population.source + ' ' + population.name;
  }

  var COLOURS = {
    bar: '#a3adb8',
    marker: '#d62728',
    normal: 'rgba(76, 175, 80, 0.10)',
    intermediate: 'rgba(255, 152, 0, 0.18)',
    pathogenic: 'rgba(229, 57, 53, 0.16)',
  };

  function escapeXml(text) {
    return String(text).replace(/[&<>"']/g, function (c) {
      return {'&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;'}[c];
    });
  }

  function total(points) {
    return points.reduce(function (sum, p) { return sum + p.count; }, 0);
  }

  // integer ticks, about `target` of them, on a 1/2/5 x 10^n step
  function ticks(min, max, target) {
    var span = Math.max(1, max - min);
    var raw = span / target;
    var magnitude = Math.pow(10, Math.floor(Math.log10(raw)));
    var step = [1, 2, 5, 10].map(function (m) { return m * magnitude; }).find(function (s) { return s >= raw; });
    step = Math.max(1, Math.round(step));
    var out = [];
    for (var t = Math.ceil(min / step) * step; t <= max; t += step) out.push(t);
    return out;
  }

  // population catalog entry {repeats: [], counts: []} -> [{repeats, count}]
  function pointsFromCatalog(entry) {
    if (!entry) return [];
    return entry.repeats.map(function (r, i) { return {repeats: r, count: entry.counts[i]}; });
  }

  // {repeats: count} -> [{repeats, count}], sorted
  function pointsFromCounts(counts) {
    return Object.keys(counts || {}).map(function (r) { return {repeats: Number(r), count: counts[r]}; })
      .filter(function (p) { return isFinite(p.repeats); })
      .sort(function (a, b) { return a.repeats - b.repeats; });
  }

  function populationChartSVG(options) {
    var bars = options.bars || [];
    var overlays = (options.overlays || []).filter(function (o) { return o.points && o.points.length; });
    var overlayAll = [].concat.apply([], overlays.map(function (o) { return o.points; }));
    var markers = (options.markers || []).filter(function (m) { return isFinite(m.repeats); });
    var disease = (options.diseases || [])[0] || null;
    var width = options.width || 640;
    var height = options.height || 220;
    var margin = {top: 34, right: 16, bottom: 36, left: 44};
    var plotW = width - margin.left - margin.right;
    var plotH = height - margin.top - margin.bottom;

    if (!bars.length && !overlays.length) {
      return '<svg class="population-chart" xmlns="http://www.w3.org/2000/svg" width="' + width + '" height="40">' +
        '<text x="8" y="24" font-size="12" fill="#777">No distribution data for this locus</text></svg>';
    }

    // The x axis fits the bulk of the alleles (99.5% of each distribution, plus some room), so a long tail can't
    // squash the chart into a sliver: alleles beyond that limit are folded into one 'N+' bar. Sample alleles and the pathogenic cutoff
    // extend the axis when they are near it; further out they are pinned to the right edge with an arrow label
    var bulk = Math.max.apply(null, [bulkMax(bars)].concat(overlays.map(function (o) { return bulkMax(o.points); })));
    var limit = Math.max(bulk + 25, bulk * 2);
    var dataMax = Math.max.apply(null, bars.concat(overlayAll).map(function (p) { return p.repeats; }));
    var hi = Math.min(dataMax, limit);
    var onScale = markers.filter(function (m) { return m.repeats <= limit; });
    var offScale = markers.filter(function (m) { return m.repeats > limit; });
    onScale.forEach(function (m) { hi = Math.max(hi, m.repeats); });
    var cutoff = disease && isFinite(disease.pathogenic) ? disease.pathogenic : null;
    var cutoffOffScale = cutoff !== null && cutoff > limit;
    if (cutoff !== null && !cutoffOffScale) hi = Math.max(hi, cutoff + 2);

    var barsFolded = fold(bars, hi);
    var overlaysFolded = overlays.map(function (o) { return fold(o.points, hi); });
    var anyOver = barsFolded.over || overlaysFolded.some(function (f) { return f.over; });
    var overflowAt = anyOver ? hi + 1 : null;
    var lows = barsFolded.kept.concat([].concat.apply([], overlaysFolded.map(function (f) { return f.kept; })))
      .map(function (p) { return p.repeats; })
      .concat(onScale.map(function (m) { return m.repeats; }));
    var xMin = Math.max(0, Math.min.apply(null, lows.length ? lows : [0]) - 1);
    var xMax = (overflowAt !== null ? overflowAt : hi) + 1;
    var slot = plotW / (xMax - xMin + 1);
    function x(r) { return margin.left + (r - xMin) * slot; }

    // percentages of each whole distribution, the folded tail included
    var barTotal = total(bars) || 1;
    var barPoints = barsFolded.kept.concat(barsFolded.over ? [{repeats: overflowAt, count: barsFolded.over, overflow: true}] : []);
    var lines = overlays.map(function (o, n) {
      var folded = overlaysFolded[n];
      var points = folded.kept.concat(folded.over ? [{repeats: overflowAt, count: folded.over, overflow: true}] : []);
      var sum = total(o.points) || 1;
      return {label: o.label, colour: o.colour, dash: o.dash, points: points, pct: points.map(function (p) { return 100 * p.count / sum; })};
    });
    var barPct = barPoints.map(function (p) { return 100 * p.count / barTotal; });
    var yMax = Math.max.apply(null, barPct.concat([].concat.apply([], lines.map(function (l) { return l.pct; }))).concat([1]));
    yMax = Math.ceil(yMax / 5) * 5 || 5;
    function y(pct) { return margin.top + plotH - (pct / yMax) * plotH; }

    var svg = [];
    svg.push('<svg class="population-chart" xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ' + width + ' ' + height +
      '" width="100%" style="max-width:' + width + 'px" role="img">');

    // range shading, up to the last real repeat slot (not the folded tail)
    var shadeMax = overflowAt !== null ? overflowAt - 1 : xMax;
    function shade(from, to, colour, name) {
      var a = Math.max(xMin, from), b = Math.min(shadeMax, to);
      if (b < a) return;
      svg.push('<rect class="range-' + name + '" x="' + (x(a) - slot / 2).toFixed(1) + '" y="' + margin.top +
        '" width="' + ((b - a + 1) * slot).toFixed(1) + '" height="' + plotH + '" fill="' + colour + '">' +
        '<title>' + name + ' range: ' + from + (to >= 1e6 ? '+' : '-' + to) + '</title></rect>');
    }
    if (disease) {
      // the catalog's normal range can overlap its intermediate one (ATXN7: 4-35 and 28-35): intermediate wins there
      var normalEnd = disease.normal ? disease.normal[1] : null;
      if (disease.normal && disease.intermediate && disease.intermediate[0] <= normalEnd) normalEnd = disease.intermediate[0] - 1;
      if (disease.normal) shade(disease.normal[0], normalEnd, COLOURS.normal, 'normal');
      if (disease.intermediate) shade(disease.intermediate[0], disease.intermediate[1], COLOURS.intermediate, 'intermediate');
      if (cutoff !== null && !cutoffOffScale) shade(cutoff, 1e6, COLOURS.pathogenic, 'pathogenic');
    }

    // axes
    ticks(0, yMax, 4).forEach(function (t) {
      svg.push('<line x1="' + margin.left + '" x2="' + (width - margin.right) + '" y1="' + y(t) + '" y2="' + y(t) +
        '" stroke="#e5e5e5"/>');
      svg.push('<text x="' + (margin.left - 6) + '" y="' + (y(t) + 4) + '" font-size="10" text-anchor="end" fill="#555">' +
        t + '%</text>');
    });
    var tickY = height - margin.bottom + 14;
    ticks(xMin, shadeMax, 10).forEach(function (t) {
      if (overflowAt !== null && x(overflowAt) - x(t) < 24) return;  // leave room for the 'N+' label
      svg.push('<text x="' + x(t) + '" y="' + tickY + '" font-size="10" text-anchor="middle" fill="#555">' + t + '</text>');
    });
    if (overflowAt !== null) {
      svg.push('<text class="dist-overflow-label" x="' + x(overflowAt) + '" y="' + tickY +
        '" font-size="10" text-anchor="middle" fill="#555">' + overflowAt + '+</text>');
    }
    svg.push('<line x1="' + margin.left + '" x2="' + (width - margin.right) + '" y1="' + (margin.top + plotH) + '" y2="' +
      (margin.top + plotH) + '" stroke="#999"/>');
    svg.push('<text x="' + (margin.left + plotW / 2) + '" y="' + (height - 4) + '" font-size="11" text-anchor="middle" fill="#333">Repeats</text>');

    // bars
    var barWidth = Math.max(1, Math.min(slot * 0.8, 40));
    barPoints.forEach(function (p, i) {
      var label = p.overflow ? p.repeats + '+ repeats' : p.repeats + ' repeats';
      svg.push('<rect class="dist-bar' + (p.overflow ? ' dist-bar-overflow' : '') + '" data-repeats="' +
        (p.overflow ? p.repeats + '+' : p.repeats) + '" data-count="' + p.count + '" x="' + (x(p.repeats) - barWidth / 2).toFixed(1) +
        '" y="' + y(barPct[i]).toFixed(1) + '" width="' + barWidth.toFixed(1) + '" height="' +
        (margin.top + plotH - y(barPct[i])).toFixed(1) + '" fill="' + COLOURS.bar + '"' +
        (p.overflow ? ' fill-opacity="0.55" stroke="' + COLOURS.bar + '"' : '') + '>' +
        '<title>' + escapeXml(options.barLabel || 'Alleles') + ': ' + label + ', ' + p.count + ' alleles (' +
        barPct[i].toFixed(1) + '%)</title></rect>');
    });

    // overlay lines, one per population, each in its own colour
    lines.forEach(function (line) {
      var path = line.points.map(function (p, i) {
        return (i ? 'L' : 'M') + x(p.repeats).toFixed(1) + ',' + y(line.pct[i]).toFixed(1);
      }).join(' ');
      svg.push('<g class="dist-overlay-group" data-label="' + escapeXml(line.label) + '">');
      svg.push('<path class="dist-overlay" data-label="' + escapeXml(line.label) + '" d="' + path +
        '" fill="none" stroke="' + line.colour + '" stroke-width="1.75" stroke-opacity="0.9"' +
        (line.dash ? ' stroke-dasharray="6,3"' : '') + '/>');
      line.points.forEach(function (p, i) {
        svg.push('<circle cx="' + x(p.repeats).toFixed(1) + '" cy="' + y(line.pct[i]).toFixed(1) + '" r="2.5" fill="' +
          line.colour + '"><title>' + escapeXml(line.label) + ': ' + p.repeats + (p.overflow ? '+' : '') + ' repeats, ' +
          line.pct[i].toFixed(1) + '%</title></circle>');
      });
      svg.push('</g>');
    });

    // markers: on the axis, or pinned to the right edge
    var edge = width - margin.right - 2;
    onScale.concat(offScale).forEach(function (m, i) {
      var off = m.repeats > limit;
      var mx = off ? edge : x(m.repeats);
      var text = escapeXml(m.label) + ' ' + m.repeats + (off ? ' \u2192' : '');
      var labelY = margin.top - 8;
      svg.push('<line class="dist-marker' + (off ? ' dist-marker-offscale' : '') + '" data-repeats="' + m.repeats + '" x1="' + mx +
        '" x2="' + mx + '" y1="' + (margin.top - 4) + '" y2="' + (margin.top + plotH) + '" stroke="' + COLOURS.marker +
        '" stroke-width="2" stroke-dasharray="4,2"><title>' + escapeXml(m.label) + ': ' + m.repeats + ' repeats' +
        (off ? ' (off the scale)' : '') + '</title></line>');
      svg.push('<text x="' + mx + '" y="' + (labelY + (i % 2 && markersClose(onScale.concat(offScale), x, limit, edge) ? -10 : 0)) +
        '" font-size="10" text-anchor="' + (mx > width - 70 ? 'end' : mx < margin.left + 40 ? 'start' : 'middle') +
        '" fill="' + COLOURS.marker + '">' + text + '</text>');
    });

    if (cutoffOffScale) {
      svg.push('<text class="dist-cutoff-offscale" x="' + (width - margin.right) + '" y="' + (margin.top + 12 + (offScale.length ? 12 : 0)) +
        '" font-size="10" text-anchor="end" fill="#c62828">Pathogenic \u2265 ' + cutoff + ' \u2192</text>');
    }
    svg.push('</svg>');
    return svg.join('');
  }

  // the smallest repeat count at or below which 99.5% of a distribution's alleles lie
  function bulkMax(points) {
    var sum = total(points);
    if (!sum) return -Infinity;
    var sorted = points.slice().sort(function (a, b) { return a.repeats - b.repeats; });
    var cumulative = 0;
    for (var i = 0; i < sorted.length; i++) {
      cumulative += sorted[i].count;
      if (cumulative >= 0.995 * sum) return sorted[i].repeats;
    }
    return sorted[sorted.length - 1].repeats;
  }

  // a distribution split at hi: the points up to it, and the count of alleles above it
  function fold(points, hi) {
    var kept = [], over = 0;
    points.forEach(function (p) {
      if (p.repeats > hi) over += p.count;
      else kept.push(p);
    });
    return {kept: kept, over: over};
  }

  // whether two marker labels would overlap, so the second is raised
  function markersClose(markers, x, limit, edge) {
    if (markers.length < 2) return false;
    var a = markers[0].repeats > limit ? edge : x(markers[0].repeats);
    var b = markers[1].repeats > limit ? edge : x(markers[1].repeats);
    return Math.abs(a - b) < 70;
  }

  // legend HTML for the chart's colours: the bars, each overlay line, the sample markers, the ranges
  function populationChartLegend(options) {
    function item(swatch, label) {
      return '<span class="me-3 mr-3" style="white-space:nowrap">' + swatch + ' ' + escapeXml(label) + '</span>';
    }
    function box(colour) {
      return '<span style="display:inline-block;width:12px;height:12px;vertical-align:-1px;background:' + colour +
        ';border:1px solid #ccc"></span>';
    }
    function line(colour, dashed) {
      return '<span style="display:inline-block;width:16px;border-top:2px ' + (dashed ? 'dashed' : 'solid') + ' ' + colour +
        ';vertical-align:3px"></span>';
    }
    var parts = [item(box(COLOURS.bar), options.barLabel || 'Alleles')];
    (options.overlays || []).forEach(function (o) { parts.push(item(line(o.colour, o.dash), o.label)); });
    if (options.markerLabel) parts.push(item(line(COLOURS.marker, true), options.markerLabel));
    parts.push(item(box(COLOURS.normal), 'Normal'));
    parts.push(item(box(COLOURS.intermediate), 'Intermediate'));
    parts.push(item(box(COLOURS.pathogenic), 'Pathogenic'));
    return '<small class="text-muted">' + parts.join('') + '</small>';
  }

  // checkboxes for the populations an entry has, ticked per `checked`, each with its colour swatch: a row per source
  function populationToggles(entry, checked, skip) {
    return SOURCES.map(function (source) {
      var boxes = POPULATIONS.filter(function (p) {
        return p.source === source.key && entry && entry.populations[p.key] && p.key !== skip;
      }).map(function (p) {
        return '<label class="population-toggle-label me-2 mr-2" style="white-space:nowrap;cursor:pointer;font-size:0.8rem">' +
          '<input type="checkbox" class="population-toggle" value="' + p.key + '"' + (checked.indexOf(p.key) >= 0 ? ' checked' : '') +
          ' style="vertical-align:-2px"> <span style="display:inline-block;width:14px;border-top:3px ' +
          (source.dash ? 'dashed' : 'solid') + ' ' + p.colour + ';vertical-align:3px"></span> ' + escapeXml(p.name) + '</label>';
      });
      if (!boxes.length) return '';
      return '<div class="population-source" data-source="' + source.key + '"><small class="text-muted me-2 mr-2">' +
        escapeXml(source.name) + ':</small>' + boxes.join('') + '</div>';
    }).join('');
  }

  // the overlays for the ticked populations of an entry
  function populationOverlays(entry, keys) {
    return POPULATIONS.filter(function (p) { return entry && entry.populations[p.key] && keys.indexOf(p.key) >= 0; })
      .map(function (p) {
        return {label: populationLabel(p), colour: p.colour, dash: sourceOf(p).dash, points: pointsFromCatalog(entry.populations[p.key])};
      });
  }

  global.StripyCharts = {
    populationChartSVG: populationChartSVG,
    populationChartLegend: populationChartLegend,
    populationToggles: populationToggles,
    populationOverlays: populationOverlays,
    POPULATIONS: POPULATIONS,
    SOURCES: SOURCES,
    populationLabel: populationLabel,
    pointsFromCatalog: pointsFromCatalog,
    pointsFromCounts: pointsFromCounts,
  };
})(window);
