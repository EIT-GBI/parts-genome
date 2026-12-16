export function addAtacTrack(figure, rna, coverage, peaks) {
  const {layout} = figure;
  const [start, end] = layout.meta.coordinate_range;
  const rnaAxis = `xaxis${rna.xaxis.slice(1)}`;
  const suffix = Number(rna.xaxis.slice(1)) + 1;
  const x = `x${suffix}`;
  const y = `y${suffix}`;
  const trackHeight = 76;
  const gap = 12;
  const plotHeight = layout.height - layout.margin.t - layout.margin.b;
  const addedHeight = trackHeight + gap;
  const totalHeight = plotHeight + addedHeight;

  for (const [name, axis] of Object.entries(layout)) {
    if (/^yaxis\d*$/.test(name)) {
      axis.domain = axis.domain.map(position => (position * plotHeight + addedHeight) / totalHeight);
    }
  }
  layout.height += addedHeight;
  layout[`xaxis${suffix}`] = {
    ...layout[rnaAxis], anchor: y, matches: rna.xaxis, showticklabels: true,
  };
  layout[rnaAxis].showticklabels = false;
  delete layout[rnaAxis].title;
  layout[`yaxis${suffix}`] = {
    anchor: x, domain: [0, trackHeight / totalHeight], title: {text: 'HAP1 ATAC'},
    rangemode: 'tozero', nticks: 3, fixedrange: true, gridcolor: '#eee',
  };

  const firstBin = Math.floor((start - coverage.start) / coverage.binBp);
  const lastBin = Math.ceil((end - coverage.start) / coverage.binBp);
  const rpm = coverage.rpm.slice(firstBin, lastBin);
  const positions = rpm.map((_, i) => Math.max(start, coverage.start + (firstBin + i) * coverage.binBp));
  const intervals = positions.map((left, i) => [left + 1, positions[i + 1] ?? end]);
  figure.data.push({
    name: 'HAP1 ATAC', type: 'scatter', mode: 'lines', xaxis: x, yaxis: y,
    x: [...positions, end], y: [...rpm, rpm.at(-1)], customdata: [...intervals, intervals.at(-1)],
    line: {color: '#7852a3', width: 1.2, shape: 'hv'},
    hovertemplate: 'HAP1 ATAC %{y:.3g} RPM<br>chr21:%{customdata[0]:,}–%{customdata[1]:,}<extra></extra>',
  });
  layout.shapes = [...(layout.shapes || []), ...peaks.map(([left, right]) => ({
    type: 'rect', xref: x, yref: `${y} domain`, x0: left, x1: right, y0: 0, y1: 1,
    fillcolor: '#d3b6e8', opacity: 0.45, line: {width: 0}, layer: 'below',
  }))];
}
