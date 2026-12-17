export const additionalTracks = {
  re2g: {label: 'rE2G', trace: 'rE2G association'},
  rna: {label: 'HAP1 RNA-seq', trace: 'HAP1 RNA-seq'},
  atac: {label: 'HAP1 ATAC', trace: 'HAP1 ATAC'},
};

export function availableTracks(figure) {
  const standard = Object.entries(additionalTracks).filter(([, {trace}]) => figure.data.some(item => item.name === trace));
  const extra = figure.data.filter(trace => trace.meta?.atacSourceId).map(({name, meta}) =>
    [`atac-${meta.atacSourceId}`, {label: name, trace: name}]);
  return [...standard, ...extra];
}

export function layoutTracks(source, folded, range) {
  const figure = structuredClone(source);
  const {layout} = figure;
  const hiddenAxes = new Set();
  for (const [key, {trace}] of availableTracks(figure)) {
    if (!folded.has(key)) continue;
    const {xaxis, yaxis} = figure.data.find(item => item.name === trace);
    hiddenAxes.add(xaxis);
    hiddenAxes.add(yaxis);
  }

  const margins = layout.margin.t + layout.margin.b;
  const plotHeight = layout.height - margins;
  const rows = Object.keys(layout).filter(key => /^yaxis\d*$/.test(key)).map(yKey => {
    const suffix = yKey.slice(5);
    return {x: `x${suffix}`, y: `y${suffix}`, xKey: `xaxis${suffix}`, yKey, domain: layout[yKey].domain};
  }).sort((a, b) => b.domain[1] - a.domain[1]);
  const rulerTitle = rows.map(({xKey}) => layout[xKey].title).find(Boolean);
  const visible = rows.filter(row => !hiddenAxes.has(row.y));
  const bottom = visible.at(-1);
  const gaps = new Map(rows.slice(1).map((row, index) => [row.y, rows[index].domain[0] - row.domain[1]]));
  const height = visible.reduce((total, row) => total + row.domain[1] - row.domain[0] + (gaps.get(row.y) ?? 0), 0);
  let top = height;

  for (const row of rows) {
    if (hiddenAxes.has(row.y)) {
      delete layout[row.xKey];
      delete layout[row.yKey];
      continue;
    }
    const end = top - (gaps.get(row.y) ?? 0);
    top = end - (row.domain[1] - row.domain[0]);
    layout[row.yKey].domain = [Math.max(0, top / height), Math.min(1, end / height)];
    const axis = layout[row.xKey];
    axis.range = [...range];
    axis.autorange = false;
    axis.showticklabels = row === bottom;
    if (row === bottom) {
      axis.title = rulerTitle;
      delete axis.matches;
    } else {
      axis.matches = bottom.x;
      delete axis.title;
    }
  }
  layout.height = Math.round(margins + height * plotHeight);

  const refVisible = ref => !ref || !hiddenAxes.has(ref.split(' ')[0]);
  figure.data = figure.data.filter(trace => refVisible(trace.xaxis) && refVisible(trace.yaxis));
  layout.shapes = (layout.shapes || []).filter(shape => refVisible(shape.xref) && refVisible(shape.yref));
  layout.annotations = (layout.annotations || []).filter(annotation =>
    [annotation.xref, annotation.yref, annotation.axref, annotation.ayref].every(refVisible));
  return figure;
}
