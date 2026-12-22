// Lab Toolkit — Structure tab (v1.32). Mol* + a PyMOL-style control panel. Source for structure/lab-structure.js.
import { Viewer } from 'molstar/lib/apps/viewer/app';
import { MolScriptBuilder as MS } from 'molstar/lib/mol-script/language/builder';
import { Script } from 'molstar/lib/mol-script/script';
import { StructureSelection, StructureElement, StructureProperties as SP, Structure } from 'molstar/lib/mol-model/structure';
import { Color } from 'molstar/lib/mol-util/color';
import { ColorNames } from 'molstar/lib/mol-util/color/names';
import { StateTransforms } from 'molstar/lib/mol-plugin-state/transforms';
import { createStructureRepresentationParams } from 'molstar/lib/mol-plugin-state/helpers/structure-representation-params';
import { PostprocessingParams } from 'molstar/lib/mol-canvas3d/passes/postprocessing';
import { ParamDefinition as PD } from 'molstar/lib/mol-util/param-definition';
import { alignAndSuperpose } from 'molstar/lib/mol-model/structure/structure/util/superposition';
import { tmAlign } from 'molstar/lib/mol-model/structure/structure/util/tm-align';
import { ColorThemeCategory } from 'molstar/lib/mol-theme/color/categories';
import { Vec3 } from 'molstar/lib/mol-math/linear-algebra';
import { OrderedSet } from 'molstar/lib/mol-data/int';
import { PluginCommands } from 'molstar/lib/mol-plugin/commands';
import { FocusLoci, DefaultFocusLociBindings } from 'molstar/lib/mol-plugin/behavior/dynamic/camera';
import { FocusLoci as RepFocusLoci, DefaultFocusLociBindings as RepFocusBindings } from 'molstar/lib/mol-plugin/behavior/dynamic/representation';
import { Binding } from 'molstar/lib/mol-util/binding';
import { setSubtreeVisibility } from 'molstar/lib/mol-plugin/behavior/static/state';
const setRegions = r => PluginCommands.Layout.Update(S.plugin, { state: { regionState: { ...S.plugin.layout.state.regionState, ...r } } });

const PP = PD.getDefaultValues(PostprocessingParams);
const hex = s => Color(parseInt(s.slice(1), 16));
const esc = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));

// ---------- pLDDT colour theme (B-factor column, standard AlphaFold bins) ----------
const PLDDT = [[90, 0x0053D6], [70, 0x65CBF3], [50, 0xFFDB13], [-1, 0xFF7D45]];
function plddtColor(b) { const v = b <= 1.0001 ? b * 100 : b; for (const [t, c] of PLDDT) if (v > t) return Color(c); return Color(0xFF7D45); }
const PlddtParams = {};
function PlddtTheme(ctx, props) {
  const loc = StructureElement.Location.create();
  return {
    factory: PlddtTheme, granularity: 'group', props,
    color(l) {
      if (StructureElement.Location.is(l)) return plddtColor(SP.atom.B_iso_or_equiv(l));
      if (l.aUnit) { loc.unit = l.aUnit; loc.element = l.aUnit.elements[l.aIndex]; loc.structure = l.aStructure; return plddtColor(SP.atom.B_iso_or_equiv(loc)); }
      return Color(0xAAAAAA);
    },
    description: 'pLDDT from the B-factor column (AlphaFold/Boltz): >90 dark blue, 70–90 light blue, 50–70 yellow, <50 orange',
  };
}
const PlddtProvider = {
  name: 'lab-plddt', label: 'pLDDT (B-factor)', category: ColorThemeCategory.Atom,
  factory: PlddtTheme, getParams: () => PlddtParams, defaultValues: {}, isApplicable: ctx => !!ctx.structure,
};

// ---------- presets ----------
const MAT = { matte: { metalness: 0, roughness: 1, bumpiness: 0 }, soft: { metalness: 0, roughness: 0.6, bumpiness: 0 }, gloss: { metalness: 0, roughness: 0.15, bumpiness: 0 } };
const PRESETS = {
  flat: { label: 'Flat outlined', scene: { bg: 'white', outline: 2, shadows: false, fog: false },
    target: { color: '#F2F2F4', reps: ['cartoon'] }, others: ['#E9898B', '#8F97E0', '#9ED3B6', '#F2C46D'], otherReps: ['cartoon'], flat: true, material: 'matte' },
  manuscript: { label: 'Manuscript (PyMOL)', scene: { bg: 'white', outline: 2, shadows: false, fog: false },
    target: { color: '#EEEEEE', reps: ['surface'] }, others: ['#F26B3A', '#3A8FF2', '#5DBB63', '#B05FD6'], otherReps: ['cartoon'], flat: false, material: 'soft' },
  glass: { label: 'Glass', scene: { bg: 'white', outline: 1, shadows: true, fog: false },
    target: { color: '#BDBDBD', reps: ['cartoon', 'surface'] }, others: ['#4FA593', '#3E5A75', '#D98C5F', '#8E7CC3'], otherReps: ['cartoon', 'surface'], flat: false, material: 'soft', alpha: 0.35 },
  clean: { label: 'Clean', scene: { bg: 'white', outline: 1, shadows: false, fog: false },
    target: { color: '#C9CED6', reps: ['cartoon'] }, others: ['#F26B3A', '#3A6FF2', '#5DBB63', '#F2B33A'], otherReps: ['cartoon'], flat: false, material: 'soft' },
  illustrative: { label: 'Illustrative', scene: { bg: 'white', outline: 2, shadows: true, fog: false },
    target: { color: '#A9C7E8', reps: ['spheres'] }, others: ['#F7B89C', '#B8E0B0', '#E6C3E8', '#F2DC8C'], otherReps: ['spheres'], flat: true, material: 'matte' },
  dark: { label: 'Dark slide', scene: { bg: 'black', outline: 0, shadows: false, fog: true },
    target: { color: '#7D97BA', reps: ['cartoon'] }, others: ['#F2B33A', '#F26B3A', '#9ED3B6', '#E9898B'], otherReps: ['cartoon'], flat: false, material: 'gloss' },
};

// ---------- app state ----------
const S = { viewer: null, plugin: null, structs: [], scene: { preset: 'flat', bg: 'white', outline: 2, shadows: false, fog: false },
  iface: { on: false, confirmed: false, r: 5, labels: false, refs: [], list: [] }, measure: { on: false, picks: [], items: [] }, nextId: 1, grpN: 0 };
window.LabStructure = S;

// ---------- expressions ----------
const chainTest = c => MS.core.rel.eq([MS.struct.atomProperty.macromolecular.auth_asym_id(), c]);
function chainExpr(c) { return MS.struct.generator.atomGroups({ 'chain-test': chainTest(c), 'entity-test': MS.core.rel.eq([MS.struct.atomProperty.macromolecular.entityType(), 'polymer']) }); }
function hetExpr() {
  return MS.struct.generator.atomGroups({ 'entity-test': MS.core.logic.and([
    MS.core.rel.neq([MS.struct.atomProperty.macromolecular.entityType(), 'polymer']),
    MS.core.rel.neq([MS.struct.atomProperty.macromolecular.entityType(), 'water'])]) });
}
// "A:10-20, A:25 B:3" -> expression, or null
function parseSel(text) {
  const toks = String(text).replace(/,/g, ' ').split(/\s+/).filter(Boolean);
  const groups = []; let chain = null;
  for (const t of toks) {
    const m = t.match(/^(?:([A-Za-z0-9]+):)?(-?\d+)(?:-(-?\d+))?$/) || t.match(/^([A-Za-z0-9]+):?$/);
    if (!m) return null;
    if (m.length === 2) { chain = m[1]; groups.push({ chain }); continue; }
    if (m[1]) chain = m[1];
    if (!chain) return null;
    groups.push({ chain, a: +m[2], b: m[3] !== undefined ? +m[3] : +m[2] });
  }
  if (!groups.length) return null;
  return MS.struct.combinator.merge(groups.map(g => MS.struct.generator.atomGroups(g.a === undefined ? { 'chain-test': chainTest(g.chain) } : {
    'chain-test': chainTest(g.chain),
    'residue-test': MS.core.rel.inRange([MS.struct.atomProperty.macromolecular.auth_seq_id(), g.a, g.b]) })));
}
function withinExpr(a, b, r) {
  return MS.struct.modifier.wholeResidues({ 0: MS.struct.filter.within({ 0: chainExpr(a), target: chainExpr(b), 'max-radius': r }) });
}

// ---------- structure helpers ----------
const structData = st => S.plugin.state.data.cells.get(st.topRef).obj.data;
function chainsOf(structure) {
  const map = new Map(); const loc = StructureElement.Location.create(structure);
  for (const unit of structure.units) {
    loc.unit = unit; loc.element = unit.elements[0];
    const id = SP.chain.auth_asym_id(loc), type = SP.entity.type(loc);
    if (type !== 'polymer') continue;
    if (!map.has(id)) map.set(id, { id, res: new Set(), desc: (SP.entity.pdbx_description(loc) || [])[0] || '' });
    const set = map.get(id).res;
    for (let i = 0; i < unit.elements.length; i++) { loc.element = unit.elements[i]; set.add(SP.residue.auth_seq_id(loc)); }
  }
  return [...map.values()].map(c => ({ id: c.id, n: c.res.size, desc: c.desc }));
}
function hasHet(structure) {
  const loc = StructureElement.Location.create(structure);
  for (const u of structure.units) { loc.unit = u; loc.element = u.elements[0]; const t = SP.entity.type(loc); if (t !== 'polymer' && t !== 'water') return true; }
  return false;
}
function residuesOf(structure, expr) {
  const sel = Script.getStructureSelection(expr, structure);
  const s = StructureSelection.unionStructure(sel); const out = new Map();
  const loc = StructureElement.Location.create(s);
  for (const u of s.units) { loc.unit = u; for (let i = 0; i < u.elements.length; i++) { loc.element = u.elements[i];
    const k = SP.chain.auth_asym_id(loc) + ':' + SP.residue.auth_seq_id(loc);
    if (!out.has(k)) out.set(k, { chain: SP.chain.auth_asym_id(loc), num: SP.residue.auth_seq_id(loc), name: SP.atom.label_comp_id(loc) }); } }
  return [...out.values()].sort((x, y) => x.chain.localeCompare(y.chain) || x.num - y.num);
}

// ---------- loading ----------
async function loadText(text, format, name) {
  const p = S.plugin;
  const data = await p.builders.data.rawData({ data: text, label: name });
  const traj = await p.builders.structure.parseTrajectory(data, format);
  const model = await p.builders.structure.createModel(traj);
  const structure = await p.builders.structure.createStructure(model);
  const st = { id: S.nextId++, name, rootRef: structure.ref, dataRef: data.ref, topRef: structure.ref, parts: [], open: true, visible: true };
  const data3 = structure.cell.obj.data;
  const chains = chainsOf(data3);
  st.chains = chains;
  st.atoms = data3.elementCount;
  const largest = chains.reduce((m, c) => (c.n > (m ? m.n : -1) ? c : m), null);
  chains.forEach(c => st.parts.push(newPart(c.id === largest.id ? 'target' : 'other', `Chain ${c.id}`, { kind: 'chain', chain: c.id }, `${c.n} res${c.desc ? ' · ' + c.desc : ''}`)));
  if (hasHet(data3)) st.parts.push(newPart('het', 'Ligands & glycans', { kind: 'het' }, 'non-polymer'));
  S.structs.push(st);
  applyPresetToStruct(st, S.scene.preset);
  for (const part of st.parts) await syncPart(st, part);
  st.items = ifaceItems(data3, chains, largest);
  S.plugin.managers.camera.reset(undefined, 0);
  render();
  return st;
}
function guessFormat(name) { const n = name.toLowerCase(); return n.endsWith('.pdb') || n.endsWith('.ent') ? 'pdb' : n.endsWith('.bcif') ? 'mmcif' : 'mmcif'; }
async function loadFile(file) {
  const isB = file.name.toLowerCase().endsWith('.bcif');
  const text = isB ? new Uint8Array(await file.arrayBuffer()) : await file.text();
  return loadText(text, guessFormat(file.name), file.name.replace(/\.[^.]+$/, ''));
}
// Remote structures go through the Toolkit server (/api/structure_fetch), which downloads them
// itself, so the browser does not depend on the remote site allowing cross-origin requests.
// If the server cannot be reached, the browser tries the site directly.
async function viaServer(kind, id) {
  if (!S.remote) return null;
  let r;
  try { r = await fetch(S.remote(kind, id)); } catch (e) { return null; }      // no server: try direct
  if (!r.ok) { let m; try { m = (await r.json()).error; } catch (e) { m = r.statusText; } throw new Error(m); }
  return { text: await r.text(), name: r.headers.get('X-Structure-Name') };
}
async function loadPdbId(id) {
  id = id.trim(); if (!/^[0-9][A-Za-z0-9]{3}$/.test(id)) throw new Error('A PDB ID has 4 characters, e.g. 3MZW');
  const got = await viaServer('pdb', id);
  if (got) return loadText(got.text, 'mmcif', got.name || id.toUpperCase());
  const r = await fetch(`https://files.rcsb.org/download/${id.toUpperCase()}.cif`); if (!r.ok) throw new Error('RCSB answered ' + r.status);
  return loadText(await r.text(), 'mmcif', id.toUpperCase());
}
async function loadAlphaFold(acc) {
  acc = acc.trim().toUpperCase(); if (!/^[A-Z0-9]{6,10}$/.test(acc)) throw new Error('Give a UniProt accession, e.g. P04626');
  const got = await viaServer('af', acc);
  if (got) return loadText(got.text, 'mmcif', got.name || 'AF-' + acc);
  const r = await fetch(`https://alphafold.ebi.ac.uk/api/prediction/${acc}`); if (r.status === 404 || r.status === 422) throw new Error(`AlphaFold DB has no model for ${acc}`); if (!r.ok) throw new Error('AlphaFold DB answered ' + r.status);
  const url = (await r.json())[0].cifUrl; const t = await (await fetch(url)).text();
  return loadText(t, 'mmcif', 'AF-' + acc);
}

// ---------- parts ----------
function newPart(role, label, sel, info) {
  return { id: S.nextId++, role, label, sel, info, color: '#cccccc', colorMode: 'solid', reps: { cartoon: false, surface: false, sticks: false, spheres: false }, labels: false,
    alpha: 1, flat: true, material: 'matte', surfaceKind: 'smooth', visible: true, compRef: null, repRefs: {} };
}
function applyPresetToStruct(st, key) {
  const P = PRESETS[key]; let k = 0;
  for (const part of st.parts) {
    for (const r in part.reps) part.reps[r] = false;
    part.flat = P.flat; part.material = P.material; part.alpha = 1; part.colorMode = 'solid'; part.labels = part.role === 'handle';
    const lone = part.role === 'target' && st.parts.filter(x => x.role === 'target' || x.role === 'other').length === 1;
    if (lone) { part.color = P.others[k++ % P.others.length]; P.otherReps.forEach(r => part.reps[r] = true); }
    else if (part.role === 'target') { part.color = P.target.color; P.target.reps.forEach(r => part.reps[r] = true); }
    else if (part.role === 'other') { part.color = P.others[k++ % P.others.length]; P.otherReps.forEach(r => part.reps[r] = true); }
    else if (part.role === 'het') { part.color = '#B0B0B0'; part.colorMode = 'element'; part.reps[key === 'illustrative' ? 'spheres' : 'sticks'] = true; }
    else if (part.role === 'handle' && part.origin === 'selection') { part.color = P.others[k++ % P.others.length]; P.otherReps.forEach(r => part.reps[r] = true); part.labels = false; }
    else if (part.role === 'handle') { part.color = '#F2B33A'; part.reps.sticks = true; part.labels = true; }
    if (part.reps.surface && P.alpha) part.alpha = P.alpha;
  }
}
// Groups ticked "take out of the chain" are cut from every chain part, so the chain no longer
// draws those residues and the group alone decides how they look (as a PyMOL object would).
function cutExpr(st) {
  const xs = st.parts.filter(p => p.role === 'handle' && p.cut).map(p => parseSel(p.sel.text)).filter(Boolean);
  return xs.length ? MS.struct.combinator.merge(xs) : null;
}
function partExpr(part, st) {
  if (part.sel.kind === 'chain') {
    const cut = st && cutExpr(st);
    return cut ? MS.struct.modifier.exceptBy({ 0: chainExpr(part.sel.chain), by: cut }) : chainExpr(part.sel.chain);
  }
  if (part.sel.kind === 'het') return hetExpr();
  return parseSel(part.sel.text);
}
function themeFor(part, kind) {
  const c = hex(part.color);
  if (part.colorMode === 'element' || (kind === 'sticks' && part.colorMode === 'solid'))
    return { color: 'element-symbol', colorParams: { carbonColor: { name: 'uniform', params: { value: c } } } };
  if (part.colorMode === 'solid') return { color: 'uniform', colorParams: { value: c } };
  if (part.colorMode === 'hydrophobicity') return { color: 'hydrophobicity', colorParams: {} };
  if (part.colorMode === 'plddt') return { color: 'lab-plddt', colorParams: {} };
  if (part.colorMode === 'rainbow') return { color: 'sequence-id', colorParams: {} };
  if (part.colorMode === 'sse') return { color: 'secondary-structure', colorParams: {} };
  if (part.colorMode === 'bfactor') return { color: 'uncertainty', colorParams: {} };
  return { color: 'uniform', colorParams: { value: c } };
}
function repProps(part, kind, structure) {
  const common = { ignoreLight: part.flat, material: MAT[part.material], interior: { color: hex(part.color), colorStrength: 0, substance: MAT.matte, substanceStrength: 0 } };
  const th = themeFor(part, kind);
  if (kind === 'cartoon') return { type: 'cartoon', typeParams: { ...common, helixProfile: 'rounded', aspectRatio: 4, quality: 'high' }, ...th };
  if (kind === 'surface') return part.surfaceKind === 'blobby'
    ? { type: 'gaussian-surface', typeParams: { ...common, alpha: part.alpha, quality: 'medium', smoothness: 2.5, radiusOffset: 0.5 }, ...th }
    : { type: 'molecular-surface', typeParams: { ...common, alpha: part.alpha, quality: 'high' }, ...th };
  if (kind === 'sticks') return { type: 'ball-and-stick', typeParams: { ...common, sizeFactor: 0.2 }, ...th };
  if (kind === 'spheres') return { type: 'spacefill', typeParams: { ...common }, ...th };
  if (kind === 'labels') return { type: 'label', typeParams: { level: 'residue', textSize: 0.55, background: false, borderWidth: 0.25, borderColor: Color(0xFFFFFF), tetherLength: 0, attachment: 'middle-center' }, color: 'uniform', colorParams: { value: Color(0x111111) } };
}
async function syncPart(st, part) {
  const p = S.plugin;
  if (!part.compRef) {
    const expr = partExpr(part, st); if (!expr) return;
    const cell = p.state.data.cells.get(st.topRef);
    const comp = await p.builders.structure.tryCreateComponentFromExpression(cell.transform.ref, expr, 'part-' + part.id, { label: part.label });
    if (!comp) { part.empty = true; return; }
    part.compRef = comp.ref;
  }
  const structure = p.state.data.cells.get(part.compRef).obj.data;
  const kinds = ['cartoon', 'surface', 'sticks', 'spheres', 'labels'];
  const b = p.build();
  for (const k of kinds) {
    const want = part.visible && (k === 'labels' ? part.labels : part.reps[k]);
    const ref = part.repRefs[k];
    if (want) {
      const params = createStructureRepresentationParams(p, structure, repProps(part, k, structure));
      if (ref && p.state.data.cells.has(ref)) b.to(ref).update(params);
      else { const sel = b.to(part.compRef).apply(StateTransforms.Representation.StructureRepresentation3D, params); part.repRefs[k] = sel.ref; }
    } else if (ref) { if (p.state.data.cells.has(ref)) b.delete(ref); delete part.repRefs[k]; }
  }
  await b.commit();
}
const GRP_COL = ['#F2B33A', '#E9898B', '#8F97E0', '#9ED3B6', '#F26B3A', '#3E5A75'];
// the next colour of the preset's palette that no part of this structure uses yet
function nextColour(st, P) {
  const used = new Set(st.parts.map(p => (p.color || '').toUpperCase()));
  return P.others.find(c => !used.has(c.toUpperCase())) || GRP_COL[S.grpN++ % GRP_COL.length];
}
// a group gets the scene's look: lighting, material and, on a surface, the preset's opacity
function presetFinish(part, P) {
  part.flat = P.flat; part.material = P.material; part.alpha = part.reps.surface && P.alpha ? P.alpha : 1;
}
async function addHandlePart(st, text, label, opts) {
  if (!parseSel(text)) throw new Error('Use chain:residue, e.g. B:23 or A:10-20');
  const part = newPart('handle', label || text, { kind: 'range', text }, text);
  const P = PRESETS[S.scene.preset];
  part.color = nextColour(st, P);
  // a group made from a selection is its own object: its residues leave the chain (untick to overlay)
  if (opts && opts.look) { part.origin = 'selection'; part.cut = true; P.otherReps.forEach(r => part.reps[r] = true); part.labels = false; }
  else { part.reps.sticks = true; part.labels = true; }
  presetFinish(part, P);
  st.parts.push(part); await syncPart(st, part);
  if (part.empty) { st.parts.pop(); throw new Error('No residues match ' + text); }
  if (part.cut) await rebuildChains(st);
  if (!(opts && opts.noZoom)) focusExpr(st, parseSel(text), 8);
  return part;
}
// One finish for everything, keeping each part's colour and representations: the current look's
// lighting and material, the main chain's surface kind, and the look's opacity on surfaces.
async function unifyFinish() {
  const P = PRESETS[S.scene.preset];
  for (const st of S.structs) {
    const main = st.parts.find(p => p.role === 'target') || st.parts[0];
    for (const part of st.parts) {
      part.flat = P.flat; part.material = P.material;
      if (main && part !== main) part.surfaceKind = main.surfaceKind;
      if (part.role !== 'het') part.alpha = part.reps.surface && P.alpha ? P.alpha : 1;
      await syncPart(st, part);
    }
  }
}
// rebuild the chain parts of a structure (their expressions changed): same looks, new atoms
async function rebuildChains(st) {
  const b = S.plugin.build();
  for (const p of st.parts) if (p.sel.kind === 'chain' && p.compRef) { b.delete(p.compRef); p.compRef = null; p.repRefs = {}; }
  await b.commit();
  for (const p of st.parts) if (p.sel.kind === 'chain') await syncPart(st, p);
}
async function removePart(st, part) {
  if (part.compRef) await S.plugin.build().delete(part.compRef).commit();
  st.parts = st.parts.filter(x => x !== part);
  if (part.cut) await rebuildChains(st);           // its residues go back to the chain
}

// ---------- scene ----------
function applyScene() {
  const sc = S.scene, c3d = S.plugin.canvas3d;
  const bg = sc.bg === 'black' ? 0x000000 : 0xFFFFFF;
  c3d.setProps({
    // a selection must be easy to see on every look (Mol*'s 30 % green tint vanished on flat white cartoons)
    renderer: { backgroundColor: Color(bg), selectColor: Color(0x1FBF4A), selectStrength: 0.8 },
    marking: { enabled: true, selectEdgeColor: Color(0x0F7A2E), edgeScale: 1.5 },
    transparentBackground: sc.bg === 'transparent',
    postprocessing: {
      outline: sc.outline > 0 ? { name: 'on', params: { ...PP.outline.params, scale: sc.outline, threshold: sc.outline >= 2 ? 0.2 : 0.33, color: Color(sc.bg === 'black' ? 0x000000 : 0x000000), includeTransparent: true } } : { name: 'off', params: {} },
      occlusion: sc.shadows ? { name: 'on', params: { ...PP.occlusion.params, radius: 4, bias: 0.8, samples: 32 } } : { name: 'off', params: {} },
      shadow: { name: 'off', params: {} },
    },
    cameraFog: sc.fog ? { name: 'on', params: { intensity: 40 } } : { name: 'off', params: {} },
    cameraClipping: { far: false },
  });
}
async function applyPreset(key) {
  S.scene.preset = key; Object.assign(S.scene, PRESETS[key].scene); applyScene();
  for (const st of S.structs) { applyPresetToStruct(st, key); for (const part of st.parts) await syncPart(st, part); }
  if (S.iface.on) await buildInterface();
  render();
}

// ---------- camera ----------
function focusExpr(st, expr, pad) {
  const data = structData(st); const sel = Script.getStructureSelection(expr, data);
  const loci = StructureSelection.toLociWithSourceUnits(sel);
  if (!StructureElement.Loci.isEmpty(loci)) S.plugin.managers.camera.focusLoci(loci, { extraRadius: pad || 0 });
}

// ---------- interface ----------
// Items = every polymer chain + every ligand group (by chain and residue name). Each gets a role:
// target, binder or ignore. Contacts are only drawn between binder items and target items.
function ligExpr(chain, name) {
  return MS.struct.generator.atomGroups({ 'chain-test': chainTest(chain),
    'residue-test': MS.core.rel.eq([MS.struct.atomProperty.macromolecular.label_comp_id(), name]),
    'entity-test': MS.core.rel.neq([MS.struct.atomProperty.macromolecular.entityType(), 'polymer']) });
}
function ifaceItems(structure, chains, largest) {
  const items = chains.map(c => ({ key: 'c:' + c.id, kind: 'chain', chain: c.id, label: `Chain ${c.id}`, info: `${c.n} residues${c.desc ? ' · ' + c.desc : ''}`,
    role: c.id === largest.id ? 'target' : (c.n >= 0.5 * largest.n ? 'target' : 'binder') }));
  const groups = new Map();
  for (const r of residuesOf(structure, hetExpr())) { const k = r.chain + ':' + r.name; if (!groups.has(k)) groups.set(k, { chain: r.chain, name: r.name, n: 0 }); groups.get(k).n++; }
  for (const g of groups.values()) {
    let owner = items.find(i => i.kind === 'chain' && i.chain === g.chain);
    if (!owner) owner = items.find(i => i.kind === 'chain' && residuesOf(structure, MS.struct.filter.within({ 0: ligExpr(g.chain, g.name), target: chainExpr(i.chain), 'max-radius': 2.0 })).length);
    items.push({ key: `l:${g.chain}:${g.name}`, kind: 'lig', chain: g.chain, name: g.name, label: `${g.name}${g.n > 1 ? ' ×' + g.n : ''} (chain ${g.chain})`,
      info: owner ? `bonded to chain ${owner.chain}` : 'not bonded to a protein chain', role: owner ? owner.role : 'ignore', follows: !!owner });
  }
  return items;
}
const itemExpr = it => it.kind === 'chain' ? chainExpr(it.chain) : ligExpr(it.chain, it.name);
function sideExpr(st, role) { const xs = st.items.filter(i => i.role === role).map(itemExpr); return xs.length ? MS.struct.combinator.merge(xs) : null; }
function contactExpr(it, otherSide, r) { return MS.struct.modifier.wholeResidues({ 0: MS.struct.filter.within({ 0: itemExpr(it), target: otherSide, 'max-radius': r }) }); }
function roleSummary(st) {
  if (!st) return '';
  const f = role => st.items.filter(i => i.role === role).map(i => i.kind === 'chain' ? i.chain : i.label).join(', ') || '—';
  return `Target: ${f('target')} · Binder: ${f('binder')}`;
}
function rolesDialog() {
  const st = S.structs[0]; if (!st) return toast('Load a structure first', true);
  const row = it => `<tr><td><b>${esc(it.label)}</b><div class="muted">${esc(it.info)}</div></td><td>
    <div class="svseg" role="radiogroup" aria-label="${esc(it.label)}">${['target', 'binder', 'ignore'].map(r => `<label><input type="radio" name="svrole-${esc(it.key)}" value="${r}" ${it.role === r ? 'checked' : ''}><span>${r[0].toUpperCase() + r.slice(1)}</span></label>`).join('')}</div></td></tr>`;
  const chains = st.items.filter(i => i.kind === 'chain'), ligs = st.items.filter(i => i.kind === 'lig');
  modal(`<h3>Which part is the binder, which is the target?</h3>
   <p class="muted">Contacts are shown only between Binder and Target. Put both chains of a dimer under Target to hide their contacts with each other; put every chain of a multi-chain binder, and any staple or linker stored as a ligand, under Binder. My first guess: largest chain = target.</p>
   <table class="roles"><tbody>${chains.map(row).join('')}</tbody></table>
   ${ligs.length ? `<h4>Ligands, glycans, linkers</h4><p class="muted">Each starts on the same side as the chain it sits on.</p><table class="roles"><tbody>${ligs.map(row).join('')}</tbody></table>` : ''}
   <div class="row" style="justify-content:flex-end;margin-top:12px"><button id="sv-rolesCancel">Cancel</button><button class="prim" id="sv-rolesOk">Show interface</button></div>`);
}
function readRoles() {
  const st = S.structs[0];
  for (const it of st.items) { const el = document.querySelector(`input[name="svrole-${CSS.escape(it.key)}"]:checked`); if (el) it.role = el.value; }
  if (!st.items.some(i => i.role === 'target') || !st.items.some(i => i.role === 'binder')) throw new Error('Pick at least one Target and one Binder');
}
async function clearInterface() { const b = S.plugin.build(); for (const r of S.iface.refs) if (S.plugin.state.data.cells.has(r)) b.delete(r); await b.commit(); S.iface.refs = []; S.iface.list = []; }
async function buildInterface() {
  await clearInterface();
  const st = S.structs[0]; if (!st || !S.iface.on) return;
  const T = sideExpr(st, 'target'), B = sideExpr(st, 'binder'); if (!T || !B) return;
  const p = S.plugin, data = structData(st), cell = p.state.data.cells.get(st.topRef), r = S.iface.r;
  const list = { binder: [], target: [] };
  for (const it of st.items) {
    if (it.role === 'ignore') continue;
    const other = it.role === 'target' ? B : T;
    const expr = contactExpr(it, other, r);
    const res = residuesOf(data, expr); if (!res.length) continue;
    list[it.role].push(...res);
    const comp = await p.builders.structure.tryCreateComponentFromExpression(cell.transform.ref, expr, `iface-${it.key}-${Date.now()}`, { label: `Interface ${it.label}` });
    if (!comp) continue; S.iface.refs.push(comp.ref);
    const part = it.kind === 'chain' ? partColorForChain(st, it.chain) : null;
    const look = part ? { ...part, colorMode: 'solid' } : { ...newPart('het', '', {}, ''), color: '#B0B0B0', colorMode: 'element', flat: PRESETS[S.scene.preset].flat };
    const sdata = comp.cell.obj.data;
    await p.builders.structure.representation.addRepresentation(comp, repProps(look, 'sticks', sdata));
    if (S.iface.labels) await p.builders.structure.representation.addRepresentation(comp, repProps(look, 'labels', sdata));
  }
  S.iface.list = [['Binder', list.binder], ['Target', list.target]].map(([side, res]) => ({ side, res }));
}
function focusInterface() {
  const st = S.structs[0]; if (!st) return;
  const T = sideExpr(st, 'target'), B = sideExpr(st, 'binder'); if (!T || !B) return;
  const xs = st.items.filter(i => i.role !== 'ignore').map(i => contactExpr(i, i.role === 'target' ? B : T, S.iface.r));
  focusExpr(st, MS.struct.combinator.merge(xs), 4);
}
function partColorForChain(st, chain) { return st.parts.find(x => x.sel.kind === 'chain' && x.sel.chain === chain) || null; }

// ---------- measure ----------
function atomLoci(loc) { return StructureElement.Loci(loc.structure, [{ unit: loc.unit, indices: OrderedSet.ofSingleton(OrderedSet.indexOf(loc.unit.elements, loc.element)) }]); }
// A click selects (whole residues): it never moves the camera. Shift + click adds or removes.
// Clicking empty space clears. Mol*'s sequence panel selects through the same manager.
function onClick(e) {
  if (!S.measure.on) {
    // lociSelects changes the selection AND its green marking together (the selection manager
    // alone left the green on screen after a clear, so something always looked selected)
    const L = e.current.loci, LS = S.plugin.managers.interactivity.lociSelects;
    // only the left button selects; a right click (without dragging) clears the selection
    if (e.button !== 1) { if (e.button === 2) clearSelection(); return; }
    if (!StructureElement.Loci.is(L)) { if (e.button === 1 && !(e.modifiers && e.modifiers.shift)) clearSelection(); return; }
    const res = StructureElement.Loci.extendToWholeResidues(L);
    if (e.modifiers && e.modifiers.shift) {
      const cur = S.plugin.managers.structure.selection.getLoci(res.structure);   // Shift + click on a selected residue takes it out
      const on = StructureElement.Loci.is(cur) && StructureElement.Loci.areIntersecting(cur, res);
      if (on) LS.deselect({ loci: res }); else LS.select({ loci: res });
    }
    else LS.selectOnly({ loci: res });
    return;
  }
  const loci = e.current.loci; if (!StructureElement.Loci.is(loci)) return;
  const loc = StructureElement.Loci.getFirstLocation(loci); if (!loc) return;
  const pos = loc.unit.conformation.position(loc.element, Vec3());
  const label = `${SP.chain.auth_asym_id(loc)}:${SP.atom.label_comp_id(loc)}${SP.residue.auth_seq_id(loc)} ${SP.atom.label_atom_id(loc)}`;
  S.measure.picks.push({ loci: atomLoci(loc), pos, label });
  if (S.measure.picks.length === 2) {
    const [m, n] = S.measure.picks; S.measure.picks = [];
    const d = Vec3.distance(m.pos, n.pos);
    S.plugin.managers.structure.measurement.addDistance(m.loci, n.loci).then(res => { S.measure.items.push({ d, a: m.label, b: n.label, ref: res && res.selection && res.selection.ref }); render(); });
  } else render();
}
async function clearMeasure() { const b = S.plugin.build(); for (const it of S.measure.items) if (it.ref && S.plugin.state.data.cells.has(it.ref)) b.delete(it.ref); await b.commit(); S.measure.items = []; S.measure.picks = []; }

function clearSelection() { S.plugin.managers.interactivity.lociSelects.deselectAll(); }
// residues selected per structure, as "A:10-12, A:25" text
function selectionText(st) {
  const data = structData(st); const L = S.plugin.managers.structure.selection.getLoci(data);
  if (!StructureElement.Loci.is(L) || StructureElement.Loci.isEmpty(L)) return { n: 0, text: '' };
  const by = new Map();
  StructureElement.Loci.forEachLocation(L, loc => {
    const c = SP.chain.auth_asym_id(loc), r = SP.residue.auth_seq_id(loc);
    if (!by.has(c)) by.set(c, new Set()); by.get(c).add(r);
  });
  const out = []; let n = 0;
  for (const [c, set] of by) {
    const rs = [...set].sort((a, b) => a - b); n += rs.length;
    for (let i = 0; i < rs.length;) { let j = i; while (j + 1 < rs.length && rs[j + 1] === rs[j] + 1) j++;
      out.push(`${c}:${rs[i]}${j > i ? '-' + rs[j] : ''}`); i = j + 1; }
  }
  return { n, text: out.join(', ') };
}
function selBar() {
  const box = $('#sv-selbar'); if (!box) return;
  const rows = S.structs.map(st => ({ st, ...selectionText(st) })).filter(x => x.n);
  if (!rows.length) { box.innerHTML = '<span class="muted">Click a residue to select it (Shift + click adds more, or select in the sequence). A selection can become its own group.</span>'; return; }
  box.innerHTML = rows.map(x => `<div class="selrow"><b>${x.n} residue${x.n > 1 ? 's' : ''} selected</b>${S.structs.length > 1 ? ` <span class="muted">in ${esc(x.st.name)}</span>` : ''}
    <div class="mono selt">${esc(x.text)}</div>
    <div class="row"><input type="text" class="selname" data-s="${x.st.id}" placeholder="Group name, e.g. epitope" aria-label="Group name">
      <button class="primary sm" data-act="mkgrp" data-s="${x.st.id}">Make group</button></div>
    <div class="row"><button class="sm" data-act="selzoom" data-s="${x.st.id}">Zoom to selection</button><button class="sm" data-act="selclear">Clear selection</button></div></div>`).join('');
}
function zoomToSelection(st) {
  const L = S.plugin.managers.structure.selection.getLoci(structData(st));
  if (StructureElement.Loci.is(L) && !StructureElement.Loci.isEmpty(L)) S.plugin.managers.camera.focusLoci(L, { extraRadius: 4 });
}
// Reset: the whole scene, nothing cut off, no left-over focus sticks
function resetView() {
  S.plugin.managers.structure.focus.clear();
  S.plugin.managers.camera.reset();
}

// ---------- superposition ----------
function caLoci(st, chain) {
  const data = structData(st);
  const expr = MS.struct.generator.atomGroups({ 'chain-test': chainTest(chain), 'atom-test': MS.core.rel.eq([MS.struct.atomProperty.macromolecular.label_atom_id(), 'CA']) });
  return StructureSelection.toLociWithSourceUnits(Script.getStructureSelection(expr, data));
}
async function superpose(refSt, refChain, movSt, movChain, method) {
  const A = caLoci(refSt, refChain), B = caLoci(movSt, movChain);
  let T, rmsd, n, extra = '';
  if (method === 'tm') { const r = tmAlign(A, B); T = r.bTransform; rmsd = r.rmsd; n = r.alignedLength; extra = `, TM-score ${r.tmScoreA.toFixed(3)}`; }
  else { const [r] = alignAndSuperpose([A, B]); T = r.bTransform; rmsd = r.rmsd; n = r.nAlignedElements; }
  const p = S.plugin;
  const sel = await p.build().to(movSt.topRef).insert(StateTransforms.Model.TransformStructureConformation, { transform: { name: 'matrix', params: { data: T, transpose: false } } }).commit();
  movSt.topRef = sel.ref;
  return `RMSD ${rmsd.toFixed(2)} Å over ${n} Cα (${method === 'tm' ? 'TM-align' : 'sequence alignment'}${extra})`;
}

// ---------- export ----------
async function exportPng(width, bg) {
  const prev = S.scene.bg; if (bg !== 'current') { S.scene.bg = bg; applyScene(); }
  const vp = S.plugin.canvas3d.webgl.gl.canvas; const h = Math.round(width * vp.height / vp.width);
  const helper = S.plugin.helpers.viewportScreenshot;
  // the green selection is for working, not for the figure: leave it out of the PNG
  const r0 = S.plugin.canvas3d.props.renderer;
  S.plugin.canvas3d.setProps({ renderer: { selectStrength: 0, highlightStrength: 0 }, marking: { enabled: false } });
  helper.behaviors.values.next({ ...helper.behaviors.values.value, resolution: { name: 'custom', params: { width, height: h } }, transparent: (bg === 'current' ? prev : bg) === 'transparent' });
  let uri;
  try { uri = await helper.getImageDataUri(); }
  finally { S.plugin.canvas3d.setProps({ renderer: { selectStrength: r0.selectStrength, highlightStrength: r0.highlightStrength }, marking: { enabled: true } }); }
  if (bg !== 'current') { S.scene.bg = prev; applyScene(); }
  return { uri, w: width, h };
}
function download(name, blobOrUri) {
  const a = document.createElement('a'); a.download = name;
  a.href = typeof blobOrUri === 'string' ? blobOrUri : URL.createObjectURL(blobOrUri);
  document.body.appendChild(a); a.click(); a.remove();
  if (typeof blobOrUri !== 'string') setTimeout(() => URL.revokeObjectURL(a.href), 4000);
}
const fileBase = () => (S.structs.filter(s => s.visible).map(s => s.name).join('_') || 'structure').replace(/[^A-Za-z0-9._-]+/g, '_');
async function applySession(o) {
  if (!o || o.tool !== 'Lab Toolkit / Structure') throw new Error('This is not a Structure session file');
  const missing = [];
  if (o.scene) { Object.assign(S.scene, o.scene); applyScene(); }
  for (const ss of o.structures || []) {
    const st = S.structs.find(x => x.name === ss.name); if (!st) { missing.push(ss.name); continue; }
    for (const sp of ss.parts || []) {
      let part = st.parts.find(p => JSON.stringify(p.sel) === JSON.stringify(sp.sel));
      if (!part && sp.sel && sp.sel.kind === 'range') { part = newPart('handle', sp.label, sp.sel, sp.sel.text); st.parts.push(part); }
      if (!part) continue;
      for (const k of ['label', 'color', 'colorMode', 'labels', 'alpha', 'flat', 'material', 'surfaceKind', 'visible', 'cut', 'origin']) if (sp[k] !== undefined) part[k] = sp[k];
      if (sp.reps) part.reps = { ...part.reps, ...sp.reps };
      await syncPart(st, part);
    }
    if (st.parts.some(p => p.cut)) await rebuildChains(st);
  }
  const I = o.interface, st0 = S.structs[0];
  if (I && st0 && st0.items && I.roles && Object.keys(I.roles).length) {
    for (const it of st0.items) if (I.roles[it.key]) it.role = I.roles[it.key];
    S.iface.r = I.r || 5; S.iface.labels = !!I.labels; S.iface.confirmed = true; S.iface.on = !!I.on;
    await buildInterface();
  }
  if (o.camera) S.plugin.canvas3d.camera.setState(o.camera, 0);
  return missing;
}
function sessionJson() {
  return JSON.stringify({ tool: 'Lab Toolkit / Structure', version: '1.32', saved: new Date().toString(),
    scene: S.scene, camera: S.plugin.canvas3d.camera.getSnapshot(),
    structures: S.structs.map(st => ({ name: st.name, parts: st.parts.map(p => ({ label: p.label, sel: p.sel, color: p.color, colorMode: p.colorMode, reps: p.reps, labels: p.labels, alpha: p.alpha, flat: p.flat, material: p.material, surfaceKind: p.surfaceKind, visible: p.visible, cut: !!p.cut, origin: p.origin || null })) })),
    interface: { on: S.iface.on, r: S.iface.r, labels: S.iface.labels, roles: S.structs[0] ? Object.fromEntries(S.structs[0].items.map(i => [i.key, i.role])) : {} } }, null, 1);
}

// ---------- UI ----------
const $ = s => document.querySelector(s);
let ROOT = document;
const SW = ['#F2F2F4', '#E9898B', '#8F97E0', '#9ED3B6', '#F2C46D', '#F26B3A', '#4FA593', '#3E5A75', '#BDBDBD', '#333333'];
function partCard(st, part) {
  const r = part.reps;
  const tog = (k, l) => `<button class="tg ${r[k] ? 'on' : ''}" data-act="rep" data-s="${st.id}" data-p="${part.id}" data-k="${k}">${l}</button>`;
  return `<div class="part ${part.visible ? '' : 'off'}">
  <div class="ph"><span class="dot" style="background:${esc(part.color)}"></span>
   <input class="pname" value="${esc(part.label)}" data-act="name" data-s="${st.id}" data-p="${part.id}" aria-label="Part name" title="Click to rename">
   <button class="ic" title="Show/hide" data-act="vis" data-s="${st.id}" data-p="${part.id}">${part.visible ? '◉' : '○'}</button>
   ${part.role === 'handle' ? `<button class="ic" title="Remove" data-act="rm" data-s="${st.id}" data-p="${part.id}">✕</button>` : ''}</div>
  <div class="pinfo">${esc(part.info)}</div>
  ${part.role === 'handle' ? `<label class="chk cutchk"><input type="checkbox" data-act="cut" data-s="${st.id}" data-p="${part.id}" ${part.cut ? 'checked' : ''} title="Ticked: an independent object, its residues leave the chain. Unticked: drawn on top of the chain. Removing the group always gives the residues back.">Own object (residues leave the chain; untick to overlay)</label>` : ''}
  <div class="row tgs">${tog('cartoon', 'Cartoon')}${tog('surface', 'Surface')}${tog('sticks', 'Sticks')}${tog('spheres', 'Spheres')}
   <button class="tg ${part.labels ? 'on' : ''}" data-act="lab" data-s="${st.id}" data-p="${part.id}">Labels</button></div>
  <div class="row"><label>Colour</label><select data-act="cmode" data-s="${st.id}" data-p="${part.id}">
   ${[['solid', 'Solid'], ['element', 'By element'], ['hydrophobicity', 'Hydrophobicity'], ['plddt', 'pLDDT (B-factor)'], ['bfactor', 'B-factor'], ['rainbow', 'Rainbow N→C'], ['sse', 'Secondary structure']].map(([v, l]) => `<option value="${v}" ${part.colorMode === v ? 'selected' : ''}>${l}</option>`).join('')}</select>
   <input type="color" value="${esc(part.color)}" data-act="color" data-s="${st.id}" data-p="${part.id}" aria-label="Colour"></div>
  <div class="sw">${SW.map(c => `<button style="background:${c}" title="${c}" data-act="sw" data-c="${c}" data-s="${st.id}" data-p="${part.id}"></button>`).join('')}</div>
  <details class="more"><summary>Finish</summary>
   <div class="row"><label>Lighting</label><select data-act="flat" data-s="${st.id}" data-p="${part.id}"><option value="1" ${part.flat ? 'selected' : ''}>Flat</option><option value="0" ${part.flat ? '' : 'selected'}>Lit</option></select>
    <select data-act="mat" data-s="${st.id}" data-p="${part.id}">${['matte', 'soft', 'gloss'].map(m => `<option ${part.material === m ? 'selected' : ''}>${m}</option>`).join('')}</select></div>
   <div class="row"><label>Surface</label><select data-act="skind" data-s="${st.id}" data-p="${part.id}"><option value="smooth" ${part.surfaceKind === 'smooth' ? 'selected' : ''}>Crisp</option><option value="blobby" ${part.surfaceKind === 'blobby' ? 'selected' : ''}>Blobby</option></select></div>
   <div class="row"><label>Opacity</label><input type="range" min="0.1" max="1" step="0.05" value="${part.alpha}" data-act="alpha" data-s="${st.id}" data-p="${part.id}"><span class="val">${Math.round(part.alpha * 100)}%</span></div>
  </details></div>`;
}
// Two loads of the same file sit exactly on top of each other, so the viewer looks normal
// while half of what is drawn cannot be reached from the part you are clicking. Same name, same
// atom count and same chains is a duplicate for this purpose - two genuinely different files
// that matched all three would be the same structure anyway.
function duplicateGroups() {
  const by = new Map();
  for (const st of S.structs) {
    const key = st.name + '|' + st.atoms + '|' + st.chains.map(c => c.id + ':' + c.n).join(',');
    if (!by.has(key)) by.set(key, []);
    by.get(key).push(st);
  }
  return [...by.values()].filter(g => g.length > 1);
}
function copyLabel(st) {
  const g = duplicateGroups().find(x => x.includes(st));
  return g ? ` (copy ${g.indexOf(st) + 1} of ${g.length})` : '';
}
function render() {
  const st0 = S.structs[0];
  $('#sv-empty').hidden = S.structs.length > 0;
  const dups = duplicateGroups();
  const dupWarn = !dups.length ? '' : `<div class="dupwarn">\u26a0 ${dups.map(g =>
      `<b>${esc(g[0].name)}</b> is loaded ${g.length} times, each copy exactly on top of the last.`).join(' ')}
     Hiding a chain only changes the copy it belongs to, so the cartoon looks as if it will not switch off.
     <button class="ic" data-act="dedup">Remove the extra copies</button></div>`;
  $('#sv-structs').innerHTML = dupWarn + (S.structs.length ? S.structs.map(st => `<div class="st ${st.visible ? '' : 'off'}"><span><b>${esc(st.name)}</b> <span class="muted">chain${st.chains.length > 1 ? 's' : ''} ${st.chains.map(c => esc(c.id)).join(', ')}</span></span>
   <span><button class="ic" title="${st.visible ? 'Hide' : 'Show'} this structure" data-act="stvis" data-s="${st.id}">${st.visible ? '◉' : '○'}</button><button class="ic" title="Remove" data-act="strm" data-s="${st.id}">✕</button></span></div>`).join('') : '<p class="muted">No structure loaded.</p>');
  $('#sv-presets').innerHTML = Object.entries(PRESETS).map(([k, P]) => `<button class="preset ${S.scene.preset === k ? 'on' : ''}" data-act="preset" data-k="${k}">${P.label}${k === 'flat' ? ' <small>default</small>' : ''}</button>`).join('');
  $('#sv-bg').value = S.scene.bg; $('#sv-outline').value = S.scene.outline; $('#sv-outlineV').textContent = S.scene.outline ? S.scene.outline : 'off';
  $('#sv-shadows').checked = S.scene.shadows; $('#sv-fog').checked = S.scene.fog;
  $('#sv-parts').innerHTML = S.structs.map(st => `${S.structs.length > 1 ? `<h4>${esc(st.name)}${esc(copyLabel(st))}</h4>` : ''}${st.parts.map(p => partCard(st, p)).join('')}`).join('');
  const canIf = st0 && st0.chains.length > 1;
  $('#sv-ifRoles').textContent = !st0 ? '' : !canIf ? `${st0.name} has one protein chain, so there is no interface to show.` : (S.iface.confirmed ? roleSummary(st0) : 'Binder and target not set yet');
  for (const id of ['#sv-ifOn', '#sv-ifSet', '#sv-ifFocus', '#sv-ifR', '#sv-ifLab']) $(id).disabled = !canIf;
  $('#sv-ifNote').textContent = S.structs.length > 1 ? `Uses the first structure (${S.structs[0].name}).` : '';
  $('#sv-ifOn').checked = S.iface.on; $('#sv-ifR').value = S.iface.r; $('#sv-ifRV').textContent = S.iface.r + ' Å'; $('#sv-ifLab').checked = S.iface.labels;
  $('#sv-ifList').innerHTML = S.iface.on && S.iface.list.length ? S.iface.list.map(g => `<div class="ifg"><b>${g.side}</b> <span class="muted">${g.res.length} residues</span><div class="mono">${g.res.map(x => esc(x.chain + ':' + x.name + x.num)).join(' ')}</div></div>`).join('') + `<button class="sm" data-act="copyIf">Copy list</button>` : '';
  $('#sv-mOn').classList.toggle('on', S.measure.on); $('#sv-mOn').textContent = S.measure.on ? (S.measure.picks.length ? 'Click the second atom…' : 'Click the first atom…') : 'Measure distance';
  $('#sv-mList').innerHTML = S.measure.items.map(it => `<div class="mrow"><span class="mono">${esc(it.a)} — ${esc(it.b)}</span><b>${it.d.toFixed(2)} Å</b></div>`).join('');
  const sopts = S.structs.map((st, i) => `<option value="${i}">${esc(st.name)}</option>`).join('');
  for (const id of ['#sv-supRef', '#sv-supMov']) { const cur = $(id).value; $(id).innerHTML = sopts; if (cur && $(id).querySelector(`option[value="${cur}"]`)) $(id).value = cur; }
  if (S.structs.length > 1 && $('#sv-supMov').value === $('#sv-supRef').value) $('#sv-supMov').value = '1';
  fillSupChains(); $('#sv-supGo').disabled = S.structs.length < 2;
  $('#sv-supNote').textContent = S.structs.length < 2 ? 'Load a second structure (e.g. design and crystal structure) to superpose.' : '';
  const hs = $('#sv-hStruct'); if (hs) hs.innerHTML = sopts;
  selBar();
}
function fillSupChains() {
  for (const [s, c] of [['#sv-supRef', '#sv-supRefC'], ['#sv-supMov', '#sv-supMovC']]) {
    const st = S.structs[+$(s).value || 0]; const cur = $(c).value;
    $(c).innerHTML = st ? st.chains.map(ch => `<option>${ch.id}</option>`).join('') : '';
    if (cur && st && st.chains.some(ch => ch.id === cur)) $(c).value = cur;
  }
}
function find(el) { const st = S.structs.find(s => s.id === +el.dataset.s); return [st, st && st.parts.find(p => p.id === +el.dataset.p)]; }
function busy(on, msg) { $('#sv-busy').hidden = !on; $('#sv-busy').textContent = msg || 'Working…'; }
function toast(msg, bad) { const t = $('#sv-toast'); t.textContent = msg; t.className = bad ? 'bad' : ''; t.hidden = false; clearTimeout(toast.t); toast.t = setTimeout(() => t.hidden = true, 4500); }
async function run(msg, fn) { busy(true, msg); try { await fn(); } catch (e) { console.error(e); toast(e.message || String(e), true); } finally { busy(false); render(); } }
function modal(html) { $('#sv-modalBody').innerHTML = html; $('#sv-modal').hidden = false; }

function bind() {
  ROOT.addEventListener('click', e => {
    const el = e.target.closest('[data-act]'); if (!el) return;
    const act = el.dataset.act;
    if (act === 'preset') return run('Applying look…', () => applyPreset(el.dataset.k));
    if (act === 'stvis' || act === 'strm') { const st = S.structs.find(x => x.id === +el.dataset.s); if (!st) return;
      if (act === 'stvis') { st.visible = !st.visible; setSubtreeVisibility(S.plugin.state.data, st.dataRef, !st.visible); setTimeout(() => S.plugin.managers.camera.reset(), 50); return render(); }
      return run('Removing…', async () => { if (S.structs[0] === st) { await clearInterface(); S.iface.on = false; S.iface.confirmed = false; }
        await S.plugin.build().delete(st.dataRef).commit(); S.structs = S.structs.filter(x => x !== st); }); }
    if (act === 'dedup') {
      const extra = duplicateGroups().flatMap(g => g.slice(1));
      if (!extra.length) return;
      return run('Removing the extra copies\u2026', async () => {
        for (const st of extra) {
          if (S.structs[0] === st) { await clearInterface(); S.iface.on = false; S.iface.confirmed = false; }
          await S.plugin.build().delete(st.dataRef).commit();
          S.structs = S.structs.filter(x => x !== st);
        }
        S.plugin.managers.camera.reset();
      });
    }
    if (act === 'selclear') { clearSelection(); return; }
    if (act === 'selzoom' || act === 'mkgrp') { const st = S.structs.find(x => x.id === +el.dataset.s); if (!st) return;
      if (act === 'selzoom') return zoomToSelection(st);
      const { text } = selectionText(st); const nm = (ROOT.querySelector(`.selname[data-s="${st.id}"]`) || {}).value;
      return run('Making group…', async () => { await addHandlePart(st, text, (nm || '').trim() || `Group ${st.parts.filter(p => p.role === 'handle').length + 1}`, { noZoom: true, look: true });
        clearSelection(); }); }
    const [st, part] = find(el);
    if (act === 'rep') { part.reps[el.dataset.k] = !part.reps[el.dataset.k];
      const P = PRESETS[S.scene.preset];
      if (el.dataset.k === 'surface' && part.reps.surface && P.alpha && part.alpha === 1 && !part.reps.spheres) part.alpha = P.alpha; return run(el.dataset.k === 'surface' ? 'Computing surface…' : 'Updating…', () => syncPart(st, part)); }
    if (act === 'lab') { part.labels = !part.labels; return run('Updating…', () => syncPart(st, part)); }
    if (act === 'vis') { part.visible = !part.visible; return run('Updating…', () => syncPart(st, part)); }
    if (act === 'rm') return run('Removing…', () => removePart(st, part));
    if (act === 'sw') { part.color = el.dataset.c; if (part.colorMode !== 'element') part.colorMode = 'solid'; return run('Updating…', () => syncPart(st, part)); }
    if (act === 'copyIf') { const t = S.iface.list.map(g => `${g.side}: ` + g.res.map(x => x.chain + ':' + x.name + x.num).join(', ')).join('\n'); navigator.clipboard.writeText(t).then(() => toast('Copied'), () => toast('Copy was blocked here', true)); }
  });
  ROOT.addEventListener('change', e => {
    const el = e.target; const act = el.dataset && el.dataset.act; if (!act) return;
    const [st, part] = find(el);
    if (act === 'name') { part.label = el.value; return; }
    if (act === 'cut') { part.cut = el.checked; return run('Updating…', () => rebuildChains(st)); }
    if (act === 'color') { part.color = el.value; if (part.colorMode !== 'element') part.colorMode = 'solid'; }
    if (act === 'cmode') part.colorMode = el.value;
    if (act === 'flat') part.flat = el.value === '1';
    if (act === 'mat') part.material = el.value;
    if (act === 'skind') part.surfaceKind = el.value;
    if (act === 'alpha') part.alpha = +el.value;
    run('Updating…', () => syncPart(st, part));
  });
  ROOT.addEventListener('input', e => { const el = e.target; if (el.dataset && el.dataset.act === 'alpha') el.nextElementSibling.textContent = Math.round(el.value * 100) + '%'; });
  $('#sv-file').addEventListener('change', e => { const fs = [...e.target.files]; e.target.value = ''; run('Loading…', async () => { for (const f of fs) await loadFile(f); }); });
  $('#sv-pdbGo').addEventListener('click', () => run('Fetching from RCSB…', async () => { try { await loadPdbId($('#sv-pdbId').value); } catch (e) { throw new Error(/fetch|download/i.test(e.message) ? 'Could not reach RCSB PDB (' + e.message + '). Check the internet connection, or download the file and drop it here.' : e.message); } }));
  $('#sv-afGo').addEventListener('click', () => run('Fetching from AlphaFold DB…', async () => { try { await loadAlphaFold($('#sv-afId').value); } catch (e) { throw new Error(/fetch|download/i.test(e.message) ? 'Could not reach AlphaFold DB (' + e.message + '). Check the internet connection.' : e.message); } }));
  const vp = $('#sv-viewer');
  // Mol* installs its own drag-and-drop on the viewport it owns, inside this element. A file
  // dropped on the 3D view therefore landed twice: once through Mol*'s handler, which loads it
  // with its own default representation, and once through ours. The extra copy is not in
  // S.structs, so it cannot be switched off from Parts - it looks like a structure drawn twice
  // where hiding a chain only dims one of them.
  // These listeners run in the CAPTURE phase, which reaches this element before anything inside
  // it, and stop the event there, so only our loader ever sees the file.
  const stop = e => { e.preventDefault(); e.stopPropagation(); };
  vp.addEventListener('dragover', e => { stop(e); vp.classList.add('drop'); }, true);
  vp.addEventListener('dragenter', stop, true);
  vp.addEventListener('dragleave', () => vp.classList.remove('drop'), true);
  vp.addEventListener('drop', e => { stop(e); vp.classList.remove('drop'); const fs = [...e.dataTransfer.files]; run('Loading…', async () => { for (const f of fs) await loadFile(f); }); }, true);
  $('#sv-bg').addEventListener('change', e => { S.scene.bg = e.target.value; applyScene(); });
  $('#sv-outline').addEventListener('input', e => { S.scene.outline = +e.target.value; $('#sv-outlineV').textContent = S.scene.outline || 'off'; applyScene(); });
  $('#sv-shadows').addEventListener('change', e => { S.scene.shadows = e.target.checked; applyScene(); });
  $('#sv-fog').addEventListener('change', e => { S.scene.fog = e.target.checked; applyScene(); });
  $('#sv-hGo').addEventListener('click', () => run('Adding…', async () => { const st = S.structs[+$('#sv-hStruct').value || 0]; if (!st) throw new Error('Load a structure first'); await addHandlePart(st, $('#sv-hSel').value, $('#sv-hName').value.trim()); $('#sv-hSel').value = ''; $('#sv-hName').value = ''; }));
  const ifUpd = () => run('Finding contacts…', buildInterface);
  $('#sv-ifOn').addEventListener('change', e => {
    if (e.target.checked && !S.iface.confirmed) { e.target.checked = false; return rolesDialog(); }
    S.iface.on = e.target.checked; ifUpd(); });
  $('#sv-ifSet').addEventListener('click', rolesDialog);
  ROOT.addEventListener('click', e => {
    if (e.target.id === 'sv-rolesCancel') $('#sv-modal').hidden = true;
    if (e.target.id === 'sv-rolesOk') { try { readRoles(); } catch (err) { return toast(err.message, true); }
      $('#sv-modal').hidden = true; S.iface.confirmed = true; S.iface.on = true; ifUpd(); }
  });
  $('#sv-ifR').addEventListener('input', e => { $('#sv-ifRV').textContent = e.target.value + ' Å'; });
  $('#sv-ifR').addEventListener('change', e => { S.iface.r = +e.target.value; ifUpd(); });
  $('#sv-ifLab').addEventListener('change', e => { S.iface.labels = e.target.checked; ifUpd(); });
  $('#sv-ifFocus').addEventListener('click', focusInterface);
  $('#sv-mOn').addEventListener('click', () => { S.measure.on = !S.measure.on; S.measure.picks = []; if (S.measure.on) clearSelection(); render(); });
  $('#sv-mClear').addEventListener('click', () => run('Clearing…', clearMeasure));
  $('#sv-supRef').addEventListener('change', fillSupChains); $('#sv-supMov').addEventListener('change', fillSupChains);
  $('#sv-supGo').addEventListener('click', () => run('Superposing…', async () => {
    const a = S.structs[+$('#sv-supRef').value], b = S.structs[+$('#sv-supMov').value];
    if (a === b) throw new Error('Pick two different structures');
    $('#sv-supRes').textContent = await superpose(a, $('#sv-supRefC').value, b, $('#sv-supMovC').value, $('#sv-supMethod').value);
    S.plugin.managers.camera.reset();
  }));
  $('#sv-reset').addEventListener('click', resetView);
  $('#sv-unify').addEventListener('click', () => run('Applying finish…', unifyFinish));
  $('#sv-advanced').addEventListener('change', e => setRegions({ right: e.target.checked ? 'full' : 'hidden' }));
  $('#sv-seq').addEventListener('change', e => setRegions({ top: e.target.checked ? 'full' : 'hidden' }));
  $('#sv-png').addEventListener('click', () => run('Rendering image…', async () => {
    const w = Math.max(400, Math.min(8000, +$('#sv-pngW').value || 2400));
    const { uri, w: W, h } = await exportPng(w, $('#sv-pngBg').value);
    download(fileBase() + '.png', uri); toast(`Saved ${fileBase()}.png (${W} × ${h} px)`);
  }));
  $('#sv-session').addEventListener('click', () => { if (!S.structs.length) return toast('Load a structure first', true);
    download(fileBase() + '_session.json', new Blob([sessionJson()], { type: 'application/json' })); toast(`Saved ${fileBase()}_session.json`); });
  $('#sv-sessionIn').addEventListener('change', e => { const f = e.target.files[0]; e.target.value = ''; if (!f) return;
    run('Restoring view…', async () => { const missing = await applySession(JSON.parse(await f.text()));
      toast(missing.length ? `Restored. Not loaded, so skipped: ${missing.join(', ')} — load those files and open the session again.` : 'View restored', !!missing.length); }); });
  ROOT.addEventListener('click', e => { if (e.target.id === 'sv-cpS') navigator.clipboard.writeText(sessionJson()).then(() => toast('Copied'), () => toast('Copy was blocked here', true)); if (e.target.id === 'sv-modalX' || e.target.id === 'sv-modal') $('#sv-modal').hidden = true; });
}

async function start(opts) {
  ROOT = opts.root; S.remote = opts.remote || null;
  bind();
  busy(true, 'Starting Mol*…');
  S.viewer = await Viewer.create(document.getElementById('sv-viewer'), {
    layoutIsExpanded: false, layoutShowControls: true, layoutControlsDisplay: 'landscape', layoutShowRemoteState: false, layoutShowSequence: true, layoutShowLog: false,
    layoutShowLeftPanel: false, viewportShowExpand: false, viewportShowSelectionMode: false, viewportShowAnimation: false,
    viewportShowTrajectoryControls: false, collapseLeftPanel: true, pdbProvider: 'rcsb',
  });
  S.plugin = S.viewer.plugin;
  S.plugin.representation.structure.themes.colorThemeRegistry.add(PlddtProvider);
  S.plugin.behaviors.interaction.click.subscribe(onClick);
  // Mol*'s default: a click zooms onto the residue, narrows the camera depth and draws sticks
  // around it; scrolling out then leaves most of the protein cut off. Here a click only selects.
  await S.plugin.state.updateBehavior(FocusLoci, p => { p.bindings = Object.fromEntries(Object.keys(DefaultFocusLociBindings).map(k => [k, Binding.Empty])); });
  // the second focus behaviour (structure focus: sticks around the residue, and the camera
  // follows it, e.g. on a click in the sequence) is switched off the same way
  try { await S.plugin.state.updateBehavior(RepFocusLoci, p => { p.bindings = Object.fromEntries(Object.keys(RepFocusBindings).map(k => [k, Binding.Empty])); }); } catch (e) { /* not in this build */ }
  // redraw at once when the selection changes, so its green shows without waiting for a mouse move
  S.plugin.managers.structure.selection.events.changed.subscribe(() => { selBar(); S.plugin.canvas3d && S.plugin.canvas3d.requestDraw(); });
  // and no "focus" sticks + dashed contacts around a clicked residue (Mol* adds those by itself)
  S.plugin.managers.structure.focus.behaviors.current.subscribe(v => { if (v) setTimeout(() => S.plugin.managers.structure.focus.clear(), 0); });
  applyScene();
  await setRegions({ left: 'hidden', right: 'hidden', top: 'full', bottom: 'hidden' });
  busy(false); render();
}
async function loadFiles(files) { await run('Loading…', async () => { for (const f of files) await loadFile(f); }); }
window.LabStructureStart = start;
window.LabStructureLoadFiles = loadFiles;
