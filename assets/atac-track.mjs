function appendAtacAxis(figure, trackHeight, label) {
  const {layout} = figure;
  const bottom = Object.entries(layout).find(([name, axis]) => /^yaxis\d*$/.test(name) && axis.domain[0] === 0)[1];
  const previousX = bottom.anchor;
  const previousAxis = `xaxis${previousX.slice(1)}`;
  const suffix = Number(previousX.slice(1)) + 1;
  const x = `x${suffix}`;
  const y = `y${suffix}`;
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
    ...layout[previousAxis], anchor: y, matches: previousX, showticklabels: true,
  };
  layout[previousAxis].showticklabels = false;
  delete layout[previousAxis].title;
  const axis = {anchor: x, domain: [0, trackHeight / totalHeight], title: {text: label}, fixedrange: true};
  layout[`yaxis${suffix}`] = axis;
  return {x, y, axis};
}

export function addAtacTrack(figure, coverage, peaks, {sourceId, label = 'HAP1 ATAC', unit = 'RPM'} = {}) {
  const {layout} = figure;
  const {x, y, axis} = appendAtacAxis(figure, 76, label);
  Object.assign(axis, {rangemode: 'tozero', nticks: 3, gridcolor: '#eee'});
  if (sourceId) {
    delete axis.title;
    layout.annotations = [...(layout.annotations || []), {
      text: label, showarrow: false, xref: `${x} domain`, yref: `${y} domain`, x: 0, y: 1,
      xanchor: 'left', yanchor: 'top', xshift: 4, bgcolor: '#fff', borderpad: 1, font: {size: 10},
    }];
  }
  const [left, right] = layout.meta.coordinate_range;
  const start = Math.max(left, coverage.start);
  const end = Math.min(right, coverage.end);
  const firstBin = Math.floor((start - coverage.start) / coverage.binBp);
  const lastBin = Math.ceil((end - coverage.start) / coverage.binBp);
  const values = coverage.values.slice(firstBin, lastBin);
  const positions = values.map((_, i) => Math.max(start, coverage.start + (firstBin + i) * coverage.binBp));
  const intervals = positions.map((left, i) => [left + 1, positions[i + 1] ?? end]);
  figure.data.push({
    name: label, type: 'scatter', mode: 'lines', xaxis: x, yaxis: y,
    ...(sourceId ? {meta: {atacSourceId: sourceId}} : {}),
    x: [...positions, end], y: [...values, values.at(-1)], customdata: [...intervals, intervals.at(-1)],
    line: {color: '#7852a3', width: 1.2, shape: 'hv'},
    hovertemplate: `${label} · %{y:.3g} ${unit}<br>chr21:%{customdata[0]:,}–%{customdata[1]:,}<extra></extra>`,
  });
  layout.shapes = [...(layout.shapes || []), ...peaks.map(([left, right]) => ({
    type: 'rect', xref: x, yref: `${y} domain`, x0: left, x1: right, y0: 0, y1: 1,
    fillcolor: '#d3b6e8', opacity: 0.45, line: {width: 0}, layer: 'below',
  }))];
}
