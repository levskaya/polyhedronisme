// Polyhédronisme
// ===================================================================================================
//
// Interactive Visual Recipe Chain Builder, Geometric Operator Pictographs & Live Parameter Inspector
//
// Copyright 2026, Anselm Levskaya
// Released under the MIT License

import { rewriteLegacyRecipe } from './legacy_parser.js';
import { generatePoly, parseOpList } from './parser.js';

// Round floating-point parameter values cleanly for recipe strings
export const roundParam = function (val, decimals = 3) {
  const num = Number(val);
  if (!Number.isFinite(num)) return 0;
  const factor = Math.pow(10, decimals);
  return Math.round(num * factor) / factor;
};

// Official names for all 92 Johnson Solids (J1 - J92)
export const JOHNSON_NAMES = [
  null, // 1-indexed
  'Square pyramid',
  'Pentagonal pyramid',
  'Triangular cupola',
  'Square cupola',
  'Pentagonal cupola',
  'Pentagonal rotunda',
  'Elongated triangular pyramid',
  'Elongated square pyramid',
  'Elongated pentagonal pyramid',
  'Gyroelongated square pyramid',
  'Gyroelongated pentagonal pyramid',
  'Triangular bipyramid',
  'Pentagonal bipyramid',
  'Elongated triangular bipyramid',
  'Elongated square bipyramid',
  'Elongated pentagonal bipyramid',
  'Gyroelongated square bipyramid',
  'Elongated triangular cupola',
  'Elongated square cupola',
  'Elongated pentagonal cupola',
  'Elongated pentagonal rotunda',
  'Gyroelongated triangular cupola',
  'Gyroelongated square cupola',
  'Gyroelongated pentagonal cupola',
  'Gyroelongated pentagonal rotunda',
  'Gyrobifastigium',
  'Triangular orthobicupola',
  'Square orthobicupola',
  'Square gyrobicupola',
  'Pentagonal orthobicupola',
  'Pentagonal gyrobicupola',
  'Pentagonal orthocupolarotunda',
  'Pentagonal gyrocupolarotunda',
  'Pentagonal orthobirotunda',
  'Elongated triangular orthobicupola',
  'Elongated triangular gyrobicupola',
  'Elongated square gyrobicupola',
  'Elongated pentagonal orthobicupola',
  'Elongated pentagonal gyrobicupola',
  'Elongated pentagonal orthocupolarotunda',
  'Elongated pentagonal gyrocupolarotunda',
  'Elongated pentagonal orthobirotunda',
  'Elongated pentagonal gyrobirotunda',
  'Gyroelongated triangular bicupola',
  'Gyroelongated square bicupola',
  'Gyroelongated pentagonal bicupola',
  'Gyroelongated pentagonal cupolarotunda',
  'Gyroelongated pentagonal birotunda',
  'Augmented triangular prism',
  'Biaugmented triangular prism',
  'Triaugmented triangular prism',
  'Augmented pentagonal prism',
  'Biaugmented pentagonal prism',
  'Augmented hexagonal prism',
  'Parabiaugmented hexagonal prism',
  'Metabiaugmented hexagonal prism',
  'Triaugmented hexagonal prism',
  'Augmented dodecahedron',
  'Parabiaugmented dodecahedron',
  'Metabiaugmented dodecahedron',
  'Triaugmented dodecahedron',
  'Metabiaugmented icosahedron',
  'Tridiminished icosahedron',
  'Augmented tridiminished icosahedron',
  'Augmented truncated tetrahedron',
  'Augmented truncated cube',
  'Biaugmented truncated cube',
  'Augmented truncated dodecahedron',
  'Parabiaugmented truncated dodecahedron',
  'Metabiaugmented truncated dodecahedron',
  'Triaugmented truncated dodecahedron',
  'Gyrate rhombicosidodecahedron',
  'Parabigyrate rhombicosidodecahedron',
  'Metabigyrate rhombicosidodecahedron',
  'Trigyrate rhombicosidodecahedron',
  'Diminished rhombicosidodecahedron',
  'Paragyrate diminished rhombicosidodecahedron',
  'Metagyrate diminished rhombicosidodecahedron',
  'Bigyrate diminished rhombicosidodecahedron',
  'Parabidiminished rhombicosidodecahedron',
  'Metabidiminished rhombicosidodecahedron',
  'Gyrate bidiminished rhombicosidodecahedron',
  'Tridiminished rhombicosidodecahedron',
  'Snub disphenoid',
  'Snub square antiprism',
  'Sphenocorona',
  'Augmented sphenocorona',
  'Sphenomegacorona',
  'Hebesphenomegacorona',
  'Disphenocingulum',
  'Bilunabirotunda',
  'Triangular hebesphenorotunda'
];

// Featured high-symmetry Johnson solids for quick selection
export const FEATURED_JOHNSONS = [
  { id: 6, label: 'J6 Rotunda' },
  { id: 17, label: 'J17 Gyro-Bipyramid' },
  { id: 26, label: 'J26 Gyrobifastigium' },
  { id: 34, label: 'J34 Orthobirotunda' },
  { id: 37, label: 'J37 Miller Solid' },
  { id: 48, label: 'J48 Gyro-Birotunda' },
  { id: 72, label: 'J72 Gyrate Rhombicosi.' },
  { id: 84, label: 'J84 Snub Disphenoid' },
  { id: 85, label: 'J85 Snub Antiprism' },
  { id: 88, label: 'J88 Sphenomegacorona' },
  { id: 91, label: 'J91 Bilunabirotunda' },
  { id: 92, label: 'J92 Hebesphenorotunda' }
];

// ===================================================================================================
// 24x24 Geometric SVG Pictographs for Base Polyhedra & Operators
// ===================================================================================================
// Each operator icon depicts how a single polygon face (or vertex/edge neighborhood) is subdivided
// or sculpted by the operation: dashed muted lines show the original face boundary, solid strokes
// show the resulting mesh edges, and warm accent fills highlight the characteristic new facet.

const svgWrap = (inner) =>
  `<svg class="op-svg" viewBox="0 0 24 24" width="20" height="20" fill="none" stroke="currentColor" stroke-width="1.35" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true">${inner}</svg>`;

export const BASE_ICONS = {
  T: svgWrap(`
    <polygon points="12,3 21,19 3,19" fill="currentColor" fill-opacity="0.1"/>
    <path d="M12,3 L12,13.5 M21,19 L12,13.5 M3,19 L12,13.5"/>
  `),
  C: svgWrap(`
    <polygon points="12,2.5 20.5,7.2 20.5,16.8 12,21.5 3.5,16.8 3.5,7.2" fill="currentColor" fill-opacity="0.1"/>
    <path d="M3.5,7.2 L12,12 L20.5,7.2 M12,12 L12,21.5"/>
  `),
  O: svgWrap(`
    <polygon points="12,2.5 21,12 12,21.5 3,12" fill="currentColor" fill-opacity="0.1"/>
    <path d="M12,2.5 L15.5,13.5 L12,21.5 M3,12 L15.5,13.5 L21,12 M12,2.5 L8.5,10.5 L3,12" stroke-opacity="0.85"/>
  `),
  D: svgWrap(`
    <polygon points="12,2.5 18.5,5.2 21.2,11.5 18.8,18.2 12,21.5 5.2,18.2 2.8,11.5 5.5,5.2" fill="currentColor" fill-opacity="0.1"/>
    <polygon points="12,7.2 16.6,10.5 14.8,15.8 9.2,15.8 7.4,10.5" fill="currentColor" fill-opacity="0.16"/>
    <path d="M12,2.5 L12,7.2 M21.2,11.5 L16.6,10.5 M18.8,18.2 L14.8,15.8 M5.2,18.2 L9.2,15.8 M2.8,11.5 L7.4,10.5"/>
  `),
  I: svgWrap(`
    <polygon points="12,2.5 20.2,7.2 20.2,16.8 12,21.5 3.8,16.8 3.8,7.2" fill="currentColor" fill-opacity="0.1"/>
    <polygon points="12,6.8 16.8,15.2 7.2,15.2" fill="currentColor" fill-opacity="0.16"/>
    <path d="M12,2.5 L12,6.8 M3.8,7.2 L12,6.8 L20.2,7.2 M20.2,7.2 L16.8,15.2 L20.2,16.8 M12,21.5 L16.8,15.2 M12,21.5 L7.2,15.2 L3.8,16.8 M3.8,7.2 L7.2,15.2"/>
  `),
  P: svgWrap(`
    <polygon points="12,3 19.5,6.2 17,9.8 7,9.8 4.5,6.2" fill="currentColor" fill-opacity="0.18"/>
    <path d="M4.5,6.2 L4.5,16.5 L7,20.2 L17,20.2 L19.5,16.5 L19.5,6.2"/>
    <path d="M7,9.8 L7,20.2 M17,9.8 L17,20.2"/>
  `),
  A: svgWrap(`
    <polygon points="12,3 19,6.5 16.5,10 7.5,10 5,6.5" fill="currentColor" fill-opacity="0.18"/>
    <path d="M5,6.5 L4.5,16.2 L12,20.5 L19.5,16.2 L19,6.5"/>
    <path d="M7.5,10 L4.5,16.2 M7.5,10 L12,20.5 L16.5,10 L19.5,16.2"/>
  `),
  Y: svgWrap(`
    <polygon points="12,3 20.5,16.5 13.5,20.5 3.5,17" fill="currentColor" fill-opacity="0.12"/>
    <path d="M12,3 L13.5,20.5"/>
    <path d="M3.5,17 L10.5,13.5 L20.5,16.5" stroke-dasharray="1.8 1.8" stroke-opacity="0.5"/>
  `),
  U: svgWrap(`
    <polygon points="8.5,5.5 15.5,5.5 17.2,8.5 12,10 6.8,8.5" fill="currentColor" fill-opacity="0.2"/>
    <polygon points="3,14.5 6.8,8.5 12,10 17.2,8.5 21,14.5 17.5,19 6.5,19" fill="currentColor" fill-opacity="0.08"/>
    <path d="M6.8,8.5 L6.5,19 M12,10 L12,19 M17.2,8.5 L17.5,19"/>
  `),
  V: svgWrap(`
    <polygon points="8.5,5.5 15.5,5.5 17.2,8.5 12,10 6.8,8.5" fill="currentColor" fill-opacity="0.2"/>
    <polygon points="3,14.8 6.8,8.5 12,10 17.2,8.5 21,14.8 17.5,19 6.5,19" fill="currentColor" fill-opacity="0.08"/>
    <path d="M6.8,8.5 L6.5,19 L12,10 L17.5,19 L17.2,8.5"/>
  `),
  J: svgWrap(`
    <polygon points="12,2.5 19,6.5 20.5,14 15.5,20.5 8.5,20.5 3.5,14 5,6.5" fill="currentColor" fill-opacity="0.12"/>
    <polygon points="8.5,9.5 15.5,9.5 15.5,15.5 8.5,15.5" fill="currentColor" fill-opacity="0.18"/>
    <path d="M12,2.5 L8.5,9.5 M12,2.5 L15.5,9.5 M19,6.5 L15.5,9.5 M20.5,14 L15.5,15.5 M15.5,20.5 L15.5,15.5 M8.5,20.5 L8.5,15.5 M3.5,14 L8.5,15.5 M5,6.5 L8.5,9.5"/>
  `)
};

export const OP_ICONS = {
  // d: Dual — swaps faces and vertices (dual diamond across primal square)
  d: svgWrap(`
    <rect x="5" y="5" width="14" height="14" stroke-dasharray="2 2" stroke-opacity="0.45"/>
    <polygon points="12,2.5 21.5,12 12,21.5 2.5,12" fill="#c84b31" fill-opacity="0.18"/>
    <circle cx="12" cy="12" r="1.8" fill="currentColor"/>
    <path d="M12,2.5 L12,21.5 M2.5,12 L21.5,12" stroke-opacity="0.6"/>
  `),
  // a: Ambo — midpoints connected to form inscribed rectified polygon
  a: svgWrap(`
    <rect x="4" y="4" width="16" height="16" stroke-dasharray="2 2" stroke-opacity="0.45"/>
    <polygon points="12,4 20,12 12,20 4,12" fill="#c84b31" fill-opacity="0.22"/>
  `),
  // t: Truncate — slices off corners of the polygon
  t: svgWrap(`
    <rect x="4" y="4" width="16" height="16" stroke-dasharray="1.8 2" stroke-opacity="0.4"/>
    <polygon points="8.5,4 15.5,4 20,8.5 20,15.5 15.5,20 8.5,20 4,15.5 4,8.5" fill="#c84b31" fill-opacity="0.18"/>
  `),
  // k: Kis — raises an N-pyramid from face corners to center apex
  k: svgWrap(`
    <rect x="4" y="4" width="16" height="16"/>
    <polygon points="4,20 20,20 12,12" fill="#c84b31" fill-opacity="0.24"/>
    <path d="M4,4 L20,20 M20,4 L4,20"/>
    <circle cx="12" cy="12" r="1.7" fill="currentColor"/>
  `),
  // j: Join — dual of ambo; rhombic faces straddling original edges
  j: svgWrap(`
    <rect x="5" y="5" width="14" height="14" stroke-dasharray="1.8 2" stroke-opacity="0.35"/>
    <polygon points="12,5 19,12 12,19 5,12" fill="#c84b31" fill-opacity="0.2"/>
    <path d="M5,5 L19,19 M19,5 L5,19"/>
  `),
  // e: Expand — pulls faces apart with edge bands & corner triangles
  e: svgWrap(`
    <rect x="4" y="4" width="16" height="16"/>
    <rect x="8.2" y="8.2" width="7.6" height="7.6" fill="#c84b31" fill-opacity="0.24"/>
    <path d="M8.2,4 L8.2,8.2 M15.8,4 L15.8,8.2 M8.2,15.8 L8.2,20 M15.8,15.8 L15.8,20 M4,8.2 L8.2,8.2 M15.8,8.2 L20,8.2 M4,15.8 L8.2,15.8 M15.8,15.8 L20,15.8"/>
  `),
  // b: Bevel — omnitruncation (inset octagon + bevelled edges & corners)
  b: svgWrap(`
    <rect x="3.5" y="3.5" width="17" height="17" stroke-opacity="0.7"/>
    <polygon points="9.5,6.5 14.5,6.5 17.5,9.5 17.5,14.5 14.5,17.5 9.5,17.5 6.5,14.5 6.5,9.5" fill="#c84b31" fill-opacity="0.22"/>
    <path d="M9.5,6.5 L7.5,3.5 M14.5,6.5 L16.5,3.5 M17.5,9.5 L20.5,7.5 M17.5,14.5 L20.5,16.5 M14.5,17.5 L16.5,20.5 M9.5,17.5 L7.5,20.5 M6.5,14.5 L3.5,16.5 M6.5,9.5 L3.5,7.5"/>
  `),
  // o: Ortho — subdivides face into 4 quads meeting at center via edge midpoints
  o: svgWrap(`
    <rect x="4" y="4" width="16" height="16"/>
    <rect x="12" y="4" width="8" height="8" fill="#c84b31" fill-opacity="0.22"/>
    <path d="M12,4 L12,20 M4,12 L20,12"/>
  `),
  // m: Meta — full barycentric subdivision (8 triangles around center)
  m: svgWrap(`
    <rect x="4" y="4" width="16" height="16"/>
    <polygon points="12,12 20,4 20,12" fill="#c84b31" fill-opacity="0.25"/>
    <path d="M12,4 L12,20 M4,12 L20,12 M4,4 L20,20 M20,4 L4,20"/>
  `),
  // n: Inset / Extrude — concentric inset face connected at corners with 3D relief
  n: svgWrap(`
    <rect x="3.5" y="3.5" width="17" height="17"/>
    <rect x="8.2" y="8.2" width="7.6" height="7.6" fill="#c84b31" fill-opacity="0.28"/>
    <path d="M3.5,3.5 L8.2,8.2 M20.5,3.5 L15.8,8.2 M20.5,20.5 L15.8,15.8 M3.5,20.5 L8.2,15.8"/>
  `),
  // x: Extrude — straight prism extrusion along face normal
  x: svgWrap(`
    <rect x="4" y="8" width="11.5" height="11.5" stroke-opacity="0.65"/>
    <path d="M4,8 L8.5,4 M15.5,8 L20,4 M15.5,19.5 L20,15.5 M4,19.5 L8.5,15.5" stroke-opacity="0.75"/>
    <rect x="8.5" y="4" width="11.5" height="11.5" fill="#c84b31" fill-opacity="0.24"/>
  `),
  // l: Loft — coplanar flat inset collar
  l: svgWrap(`
    <rect x="3.5" y="3.5" width="17" height="17"/>
    <rect x="8.8" y="8.8" width="6.4" height="6.4"/>
    <path d="M3.5,3.5 L8.8,8.8 M20.5,3.5 L15.2,8.8 M20.5,20.5 L15.2,15.2 M3.5,20.5 L8.8,15.2" stroke-dasharray="1.6 1.6"/>
  `),
  // H: Hollow — skeletal frame with open cutout window
  H: svgWrap(`
    <path fill-rule="evenodd" d="M3.5,3.5 H20.5 V20.5 H3.5 Z M8.2,8.2 V15.8 H15.8 V8.2 Z" fill="#c84b31" fill-opacity="0.24"/>
    <rect x="3.5" y="3.5" width="17" height="17"/>
    <rect x="8.2" y="8.2" width="7.6" height="7.6"/>
  `),
  // c: Chamfer — hexagonal bevels along edges, keeping corners
  c: svgWrap(`
    <rect x="3.5" y="3.5" width="17" height="17"/>
    <rect x="7.8" y="7.8" width="8.4" height="8.4" fill="#c84b31" fill-opacity="0.18"/>
    <path d="M3.5,3.5 L7.8,7.8 M20.5,3.5 L16.2,7.8 M20.5,20.5 L16.2,16.2 M3.5,20.5 L7.8,16.2"/>
  `),
  // P: Perspectiva — Jamnitzer 4-pointed star stellation on face
  P: svgWrap(`
    <rect x="4" y="4" width="16" height="16" stroke-opacity="0.5"/>
    <polygon points="12,8.5 15.5,12 12,15.5 8.5,12" fill="#c84b31" fill-opacity="0.25"/>
    <path d="M4,4 L12,8.5 L20,4 L15.5,12 L20,20 L12,15.5 L4,20 L8.5,12 Z"/>
  `),
  // g: Gyro — chiral pinwheel of 5-sided kites from center to 1/3 edge points
  g: svgWrap(`
    <rect x="4" y="4" width="16" height="16"/>
    <polygon points="12,12 9,4 20,4 20,9" fill="#c84b31" fill-opacity="0.22"/>
    <path d="M12,12 L9,4 M12,12 L20,9 M12,12 L15,20 M12,12 L4,15"/>
    <circle cx="12" cy="12" r="1.4" fill="currentColor"/>
  `),
  // s: Snub — chiral rotated central polygon surrounded by triangles
  s: svgWrap(`
    <rect x="4" y="4" width="16" height="16"/>
    <polygon points="10,6.2 17.8,10 14,17.8 6.2,14" fill="#c84b31" fill-opacity="0.24"/>
    <path d="M4,4 L10,6.2 M20,4 L10,6.2 M20,4 L17.8,10 M20,20 L17.8,10 M20,20 L14,17.8 M4,20 L14,17.8 M4,20 L6.2,14 M4,4 L6.2,14"/>
  `),
  // p: Propellor — skewed inner square touching 1/3 points of outer edges
  p: svgWrap(`
    <rect x="4" y="4" width="16" height="16"/>
    <polygon points="9.2,4 20,9.2 14.8,20 4,14.8" fill="#c84b31" fill-opacity="0.22"/>
  `),
  // w: Whirl — small rotated center polygon with spiraling hexagonal blades
  w: svgWrap(`
    <rect x="4" y="4" width="16" height="16"/>
    <polygon points="10.8,8.5 15.5,10.8 13.2,15.5 8.5,13.2" fill="#c84b31" fill-opacity="0.26"/>
    <path d="M10.8,8.5 L9,4 M15.5,10.8 L20,9 M13.2,15.5 L15,20 M8.5,13.2 L4,15"/>
  `),
  // q: Quinto — inner diamond connected perpendicularly to edge midpoints
  q: svgWrap(`
    <rect x="4" y="4" width="16" height="16"/>
    <polygon points="12,7.5 16.5,12 12,16.5 7.5,12" fill="#c84b31" fill-opacity="0.24"/>
    <path d="M12,4 L12,7.5 M20,12 L16.5,12 M12,20 L12,16.5 M4,12 L7.5,12"/>
  `),
  // L: Lace — inner diamond laced to outer corners with edge & corner triangles
  L: svgWrap(`
    <rect x="4" y="4" width="16" height="16"/>
    <polygon points="12,7.5 16.5,12 12,16.5 7.5,12" fill="#c84b31" fill-opacity="0.24"/>
    <path d="M4,4 L12,7.5 L20,4 L16.5,12 L20,20 L12,16.5 L4,20 L7.5,12 Z"/>
  `),
  // I: Join-Lace — inner diamond with rhombic bridges across edges
  I: svgWrap(`
    <rect x="4" y="4" width="16" height="16" stroke-dasharray="1.8 1.8" stroke-opacity="0.45"/>
    <polygon points="12,8 16,12 12,16 8,12" fill="#c84b31" fill-opacity="0.24"/>
    <path d="M4,4 L12,8 L20,4 M20,4 L16,12 L20,20 M20,20 L12,16 L4,20 M4,20 L8,12 L4,4"/>
  `),
  // K: Stake — Lace triangles plus central cross meeting at face centroid
  K: svgWrap(`
    <rect x="4" y="4" width="16" height="16"/>
    <polygon points="4,4 12,7.5 20,4" fill="#c84b31" fill-opacity="0.2"/>
    <path d="M4,4 L12,7.5 L20,4 L16.5,12 L20,20 L12,16.5 L4,20 L7.5,12 Z"/>
    <path d="M12,7.5 L12,16.5 M7.5,12 L16.5,12"/>
  `),
  // r: Reflect — chiral mirror reflection
  r: svgWrap(`
    <path d="M12,3 L12,21" stroke-dasharray="2 2"/>
    <polygon points="3.5,12 9,6.5 9,17.5" fill="currentColor" fill-opacity="0.14"/>
    <polygon points="20.5,12 15,6.5 15,17.5" fill="#c84b31" fill-opacity="0.24"/>
  `),
  // C: Canonicalize — planar faces tangent to unit midsphere
  C: svgWrap(`
    <circle cx="12" cy="12" r="9" stroke-dasharray="2 2" stroke-opacity="0.55"/>
    <polygon points="12,3.5 19.8,8.5 16.8,18.2 7.2,18.2 4.2,8.5" fill="#c84b31" fill-opacity="0.2"/>
    <circle cx="12" cy="12" r="1.4" fill="currentColor"/>
  `),
  // S: Symmetrize — point-group & cellular symmetry projection
  S: svgWrap(`
    <polygon points="12,3 20.5,8.5 17.5,19 6.5,19 3.5,8.5" fill="#c84b31" fill-opacity="0.2"/>
    <path d="M12,2 L12,22 M3,11.5 L21,11.5" stroke-dasharray="1.8 1.8" stroke-opacity="0.65"/>
    <polygon points="12,6.8 16.5,10.2 14.8,15.8 9.2,15.8 7.5,10.2" fill="#c84b31" fill-opacity="0.24"/>
  `),
  // A: Adjust — spherical relaxation
  A: svgWrap(`
    <circle cx="12" cy="12" r="8.8" fill="#c84b31" fill-opacity="0.15"/>
    <ellipse cx="12" cy="12" rx="8.8" ry="3.8" stroke-opacity="0.65"/>
    <ellipse cx="12" cy="12" rx="3.8" ry="8.8" stroke-opacity="0.65"/>
  `),
  // u: Subdivide (Goldberg-Coxeter trisub) — triangular lattice subdivision
  u: svgWrap(`
    <polygon points="12,3.5 21,19.5 3,19.5" fill="#c84b31" fill-opacity="0.16"/>
    <path d="M9,8.8 L15,8.8 M6,14.2 L18,14.2"/>
    <path d="M9,8.8 L15,19.5 M6,14.2 L9,19.5 M15,8.8 L9,19.5 M18,14.2 L15,19.5"/>
  `),
  // Z: Triangulate — polygon sliced by diagonals into triangles
  Z: svgWrap(`
    <polygon points="12,3.5 20.5,9.8 17.2,19.8 6.8,19.8 3.5,9.8" fill="#c84b31" fill-opacity="0.16"/>
    <path d="M12,3.5 L17.2,19.8 M12,3.5 L6.8,19.8"/>
  `)
};

// ===================================================================================================
// Base Polyhedra Catalog (11 Seed Families)
// ===================================================================================================

export const BASE_CATALOG = [
  {
    op: 'T',
    name: 'Tetrahedron',
    shortName: 'Tetra',
    group: 'platonic',
    summary: '4 triangles, 4 vertices',
    svg: BASE_ICONS.T,
    params: []
  },
  {
    op: 'C',
    name: 'Cube',
    shortName: 'Cube',
    group: 'platonic',
    summary: '6 squares, 8 vertices',
    svg: BASE_ICONS.C,
    params: []
  },
  {
    op: 'O',
    name: 'Octahedron',
    shortName: 'Octa',
    group: 'platonic',
    summary: '8 triangles, 6 vertices',
    svg: BASE_ICONS.O,
    params: []
  },
  {
    op: 'D',
    name: 'Dodecahedron',
    shortName: 'Dodeca',
    group: 'platonic',
    summary: '12 pentagons, 20 vertices',
    svg: BASE_ICONS.D,
    params: []
  },
  {
    op: 'I',
    name: 'Icosahedron',
    shortName: 'Icosa',
    group: 'platonic',
    summary: '20 triangles, 12 vertices',
    svg: BASE_ICONS.I,
    params: []
  },
  {
    op: 'P',
    name: 'Prism',
    shortName: 'Prism',
    group: 'family',
    summary: 'N-sided prism (2 N-gons + N squares)',
    svg: BASE_ICONS.P,
    defaultArgs: [5],
    params: [
      {
        key: 'n',
        label: 'Polygon Sides (N)',
        type: 'int',
        min: 3,
        max: 24,
        step: 1,
        default: 5,
        presets: [3, 4, 5, 6, 7, 8, 10, 12]
      }
    ]
  },
  {
    op: 'A',
    name: 'Antiprism',
    shortName: 'Antiprism',
    group: 'family',
    summary: 'N-sided antiprism (2 N-gons + 2N triangles)',
    svg: BASE_ICONS.A,
    defaultArgs: [5],
    params: [
      {
        key: 'n',
        label: 'Polygon Sides (N)',
        type: 'int',
        min: 3,
        max: 24,
        step: 1,
        default: 5,
        presets: [3, 4, 5, 6, 7, 8, 10, 12]
      }
    ]
  },
  {
    op: 'Y',
    name: 'Pyramid',
    shortName: 'Pyramid',
    group: 'family',
    summary: 'N-sided pyramid (1 N-gon base + N triangles)',
    svg: BASE_ICONS.Y,
    defaultArgs: [4],
    params: [
      {
        key: 'n',
        label: 'Base Sides (N)',
        type: 'int',
        min: 3,
        max: 24,
        step: 1,
        default: 4,
        presets: [3, 4, 5, 6, 7, 8, 10, 12]
      }
    ]
  },
  {
    op: 'U',
    name: 'Cupola',
    shortName: 'Cupola',
    group: 'family',
    summary: 'N-gon top, 2N-gon base, alternating squares & triangles',
    svg: BASE_ICONS.U,
    defaultArgs: [4],
    params: [
      {
        key: 'n',
        label: 'Top Polygon Sides (N)',
        type: 'int',
        min: 3,
        max: 12,
        step: 1,
        default: 4,
        presets: [3, 4, 5, 6, 7, 8]
      }
    ]
  },
  {
    op: 'V',
    name: 'Anticupola',
    shortName: 'Anticupola',
    group: 'family',
    summary: 'N-gon top, 2N-gon base, band of 3N triangles',
    svg: BASE_ICONS.V,
    defaultArgs: [4],
    params: [
      {
        key: 'n',
        label: 'Top Polygon Sides (N)',
        type: 'int',
        min: 3,
        max: 12,
        step: 1,
        default: 4,
        presets: [3, 4, 5, 6, 7, 8]
      }
    ]
  },
  {
    op: 'J',
    name: 'Johnson Solid',
    shortName: 'Johnson',
    group: 'johnson',
    summary: '92 strictly convex non-uniform regular-faced polyhedra (J1–J92)',
    svg: BASE_ICONS.J,
    defaultArgs: [37],
    params: [
      {
        key: 'n',
        label: 'Johnson Solid (J1–J92)',
        type: 'johnson',
        min: 1,
        max: 92,
        step: 1,
        default: 37
      }
    ]
  }
];

export const BASE_BY_CODE = Object.fromEntries(BASE_CATALOG.map(b => [b.op, b]));

// ===================================================================================================
// Operator Categories & Catalog (28 Operators)
// ===================================================================================================

export const OP_CATEGORIES = [
  { id: 'all', label: 'All Ops' },
  { id: 'core', label: 'Conway Core' },
  { id: 'sculpt', label: 'Sculpt & Extrude' },
  { id: 'chiral', label: 'Chiral & Filigree' },
  { id: 'refine', label: 'Subdivide & Refine' }
];

export const OP_CATALOG = [
  // --- CONWAY CORE ---
  {
    op: 'd',
    name: 'Dual',
    category: 'core',
    desc: 'Swaps faces and vertices: each face centroid becomes a vertex and each vertex becomes a face.',
    svg: OP_ICONS.d,
    params: []
  },
  {
    op: 'a',
    name: 'Ambo',
    category: 'core',
    desc: 'Rectifies edges by placing new vertices at edge midpoints, slicing off corners to mid-edge.',
    svg: OP_ICONS.a,
    params: []
  },
  {
    op: 't',
    name: 'Truncate',
    category: 'core',
    equiv: 'dkd',
    desc: 'Slices off vertices into new polygons (all vertices, or only vertices of valence N).',
    svg: OP_ICONS.t,
    params: [
      {
        key: 'n',
        label: 'Target Vertex Degree (N)',
        type: 'vert_degree',
        min: 0,
        max: 20,
        step: 1,
        default: 0
      }
    ],
    getParams: (args = []) => ({
      n: args.length >= 1 ? Math.max(0, Math.round(args[0])) : 0
    }),
    buildArgs: ({ n = 0 }) => {
      const ni = Math.max(0, Math.round(n));
      return ni === 0 ? [] : [ni];
    }
  },
  {
    op: 'k',
    name: 'Kis',
    category: 'core',
    desc: 'Divides each N-sided face into an N-pyramid (positive height = peak, negative = concave star dimple).',
    svg: OP_ICONS.k,
    params: [
      {
        key: 'n',
        label: 'Target Face Sides (N)',
        type: 'face_sides',
        min: 0,
        max: 24,
        step: 1,
        default: 0
      },
      {
        key: 'depth',
        label: 'Apex Height',
        type: 'float',
        min: -0.75,
        max: 0.75,
        step: 0.01,
        default: 0.1,
        presets: [
          { label: 'Deep Star (-0.4)', val: -0.4 },
          { label: 'Dimple (-0.2)', val: -0.2 },
          { label: 'Flat (0)', val: 0 },
          { label: 'Default (0.1)', val: 0.1 },
          { label: 'Peak (0.25)', val: 0.25 },
          { label: 'Spike (0.45)', val: 0.45 }
        ]
      }
    ],
    getParams: (args = []) => ({
      n: args.length >= 1 ? Math.max(0, Math.round(args[0])) : 0,
      depth: args.length >= 2 ? roundParam(args[1]) : 0.1
    }),
    buildArgs: ({ n = 0, depth = 0.1 }) => {
      const ni = Math.max(0, Math.round(n));
      const d = roundParam(depth);
      if (Math.abs(d - 0.1) < 1e-6) {
        return ni === 0 ? [] : [ni];
      }
      return [ni, d];
    }
  },
  {
    op: 'j',
    name: 'Join',
    category: 'core',
    equiv: 'dad',
    desc: 'Dual of Ambo: replaces every original edge with a rhombic/quadrilateral face.',
    svg: OP_ICONS.j,
    params: []
  },
  {
    op: 'e',
    name: 'Expand',
    category: 'core',
    equiv: 'aa',
    desc: 'Cantellation (explode): pulls original faces apart, bridged by edge squares and corner polygons.',
    svg: OP_ICONS.e,
    params: []
  },
  {
    op: 'b',
    name: 'Bevel',
    category: 'core',
    equiv: 'ta',
    desc: 'Omnitruncation: truncates both vertices and edges, doubling the number of sides on every face.',
    svg: OP_ICONS.b,
    params: []
  },
  {
    op: 'o',
    name: 'Ortho',
    category: 'core',
    equiv: 'jj',
    desc: 'Subdivides each N-gon face into N quadrilaterals meeting at the face centroid via edge midpoints.',
    svg: OP_ICONS.o,
    params: []
  },
  {
    op: 'm',
    name: 'Meta',
    category: 'core',
    equiv: 'kj',
    desc: 'Barycentric triangulation: connects each face center to both vertices and edge midpoints (2N triangles/face).',
    svg: OP_ICONS.m,
    params: []
  },

  // --- SCULPT & EXTRUDE ---
  {
    op: 'n',
    name: 'Inset',
    category: 'sculpt',
    desc: 'Insets N-sided faces (or all faces) and extrudes (+depth) or recesses (-depth) them along the normal.',
    svg: OP_ICONS.n,
    params: [
      {
        key: 'n',
        label: 'Target Face Sides (N)',
        type: 'face_sides',
        min: 0,
        max: 24,
        step: 1,
        default: 0
      },
      {
        key: 'inset',
        label: 'Inset Factor',
        type: 'float',
        min: -0.35,
        max: 0.9,
        step: 0.01,
        default: 0.5,
        presets: [
          { label: '0 (Straight)', val: 0 },
          { label: '0.25 (Wide)', val: 0.25 },
          { label: '0.4', val: 0.4 },
          { label: '0.5 (Default)', val: 0.5 },
          { label: '0.7 (Narrow)', val: 0.7 }
        ]
      },
      {
        key: 'depth',
        label: 'Normal Depth',
        type: 'float',
        min: -0.8,
        max: 0.8,
        step: 0.01,
        default: -0.2,
        presets: [
          { label: 'Well (-0.35)', val: -0.35 },
          { label: 'Dimple (-0.2)', val: -0.2 },
          { label: 'Flat (0)', val: 0 },
          { label: 'Step (+0.2)', val: 0.2 },
          { label: 'Tower (+0.4)', val: 0.4 }
        ]
      }
    ],
    getParams: (args = []) => ({
      n: args.length >= 1 ? Math.max(0, Math.round(args[0])) : 0,
      inset: args.length >= 2 ? roundParam(args[1]) : 0.5,
      depth: args.length >= 3 ? roundParam(args[2]) : -0.2
    }),
    buildArgs: ({ n = 0, inset = 0.5, depth = -0.2 }) => {
      const ni = Math.max(0, Math.round(n));
      const ins = roundParam(inset);
      const dep = roundParam(depth);
      if (Math.abs(ins - 0.5) < 1e-6 && Math.abs(dep - (-0.2)) < 1e-6) {
        return ni === 0 ? [] : [ni];
      }
      return [ni, ins, dep];
    }
  },
  {
    op: 'H',
    name: 'Hollow',
    category: 'sculpt',
    desc: 'Skeletonizes the polyhedron by punching open windows in every face with 3D frame wall thickness.',
    svg: OP_ICONS.H,
    params: [
      {
        key: 'inset',
        label: 'Window Aperture (Inset)',
        type: 'float',
        min: 0.1,
        max: 0.85,
        step: 0.01,
        default: 0.5,
        presets: [
          { label: 'Thick Rim (0.35)', val: 0.35 },
          { label: 'Balanced (0.5)', val: 0.5 },
          { label: 'Slender (0.62)', val: 0.62 },
          { label: 'Fine Wire (0.75)', val: 0.75 }
        ]
      },
      {
        key: 'thickness',
        label: 'Shell Thickness',
        type: 'float',
        min: 0.02,
        max: 0.5,
        step: 0.01,
        default: 0.2,
        presets: [
          { label: 'Paper (0.06)', val: 0.06 },
          { label: 'Light (0.12)', val: 0.12 },
          { label: 'Default (0.2)', val: 0.2 },
          { label: 'Deep (0.32)', val: 0.32 }
        ]
      }
    ],
    getParams: (args = []) => ({
      inset: args.length >= 1 ? roundParam(args[0]) : 0.5,
      thickness: args.length >= 2 ? roundParam(args[1]) : 0.2
    }),
    buildArgs: ({ inset = 0.5, thickness = 0.2 }) => {
      const ins = roundParam(inset);
      const thk = roundParam(thickness);
      if (Math.abs(ins - 0.5) < 1e-6 && Math.abs(thk - 0.2) < 1e-6) {
        return [];
      }
      return [ins, thk];
    }
  },
  {
    op: 'x',
    name: 'Extrude',
    category: 'sculpt',
    desc: 'Extrudes N-sided faces (or all faces) straight out along their normal without tapering (inset = 0).',
    svg: OP_ICONS.x,
    params: [
      {
        key: 'n',
        label: 'Target Face Sides (N)',
        type: 'face_sides',
        min: 0,
        max: 24,
        step: 1,
        default: 0
      },
      {
        key: 'depth',
        label: 'Extrude Height',
        type: 'float',
        min: -0.75,
        max: 0.75,
        step: 0.01,
        default: 0.3,
        presets: [
          { label: 'Recess (-0.25)', val: -0.25 },
          { label: 'Low (0.15)', val: 0.15 },
          { label: 'Default (0.3)', val: 0.3 },
          { label: 'Tall (0.5)', val: 0.5 }
        ]
      }
    ],
    getParams: (args = []) => ({
      n: args.length >= 1 ? Math.max(0, Math.round(args[0])) : 0,
      depth: args.length >= 2 ? roundParam(args[1]) : 0.3
    }),
    buildArgs: ({ n = 0, depth = 0.3 }) => {
      const ni = Math.max(0, Math.round(n));
      const dep = roundParam(depth);
      if (Math.abs(dep - 0.3) < 1e-6) {
        return ni === 0 ? [] : [ni];
      }
      return [ni, dep];
    }
  },
  {
    op: 'l',
    name: 'Loft',
    category: 'sculpt',
    desc: 'Insets N-sided faces (or all faces) flat within the face plane (depth = 0) with trapezoidal collars.',
    svg: OP_ICONS.l,
    params: [
      {
        key: 'n',
        label: 'Target Face Sides (N)',
        type: 'face_sides',
        min: 0,
        max: 24,
        step: 1,
        default: 0
      },
      {
        key: 'inset',
        label: 'Inset Factor',
        type: 'float',
        min: 0.05,
        max: 0.9,
        step: 0.01,
        default: 0.5,
        presets: [
          { label: '0.25', val: 0.25 },
          { label: '0.5 (Default)', val: 0.5 },
          { label: '0.7', val: 0.7 }
        ]
      }
    ],
    getParams: (args = []) => ({
      n: args.length >= 1 ? Math.max(0, Math.round(args[0])) : 0,
      inset: args.length >= 2 ? roundParam(args[1]) : 0.5
    }),
    buildArgs: ({ n = 0, inset = 0.5 }) => {
      const ni = Math.max(0, Math.round(n));
      const ins = roundParam(inset);
      if (Math.abs(ins - 0.5) < 1e-6) {
        return ni === 0 ? [] : [ni];
      }
      return [ni, ins];
    }
  },
  {
    op: 'c',
    name: 'Chamfer',
    category: 'sculpt',
    desc: 'Truncates edges into hexagonal bevel strips while preserving original vertices and face polygons.',
    svg: OP_ICONS.c,
    params: [
      {
        key: 'dist',
        label: 'Chamfer Depth',
        type: 'float',
        min: 0.1,
        max: 1.2,
        step: 0.05,
        default: 0.5,
        presets: [
          { label: 'Fine (0.25)', val: 0.25 },
          { label: 'Default (0.5)', val: 0.5 },
          { label: 'Deep (0.8)', val: 0.8 }
        ]
      }
    ],
    getParams: (args = []) => ({
      dist: args.length >= 1 ? roundParam(args[0]) : 0.5
    }),
    buildArgs: ({ dist = 0.5 }) => {
      const d = roundParam(dist);
      return Math.abs(d - 0.5) < 1e-6 ? [] : [d];
    }
  },
  {
    op: 'P',
    name: 'Perspectiva',
    category: 'sculpt',
    desc: 'Renaissance stellation from Wenzel Jamnitzer’s Perspectiva Corporum Regularium (indents edge midpoints).',
    svg: OP_ICONS.P,
    params: []
  },

  // --- CHIRAL & FILIGREE ---
  {
    op: 'g',
    name: 'Gyro',
    category: 'chiral',
    desc: 'Chiral subdivision: splits each N-gon face into a spiraling pinwheel of N pentagonal kites.',
    svg: OP_ICONS.g,
    params: []
  },
  {
    op: 's',
    name: 'Snub',
    category: 'chiral',
    equiv: 'dgd',
    desc: 'Dual of Gyro: twists and separates original faces, surrounding them with bands of chiral triangles.',
    svg: OP_ICONS.s,
    params: []
  },
  {
    op: 'p',
    name: 'Propellor',
    category: 'chiral',
    desc: 'Inscribes a rotated skew polygon inside each face surrounded by N quadrilateral propellor blades.',
    svg: OP_ICONS.p,
    params: []
  },
  {
    op: 'w',
    name: 'Whirl',
    category: 'chiral',
    desc: 'Spirals each face into a rotated inner N-gon ringed by 2E swirling hexagonal facets.',
    svg: OP_ICONS.w,
    params: []
  },
  {
    op: 'q',
    name: 'Quinto',
    category: 'chiral',
    desc: 'Inscribes a rotated inner N-gon connected to edge midpoints, creating pentagons at every corner.',
    svg: OP_ICONS.q,
    params: []
  },
  {
    op: 'L',
    name: 'Lace',
    category: 'chiral',
    desc: 'Inscribes a rotated inner face framed by a filigree ring of edge and corner triangles.',
    svg: OP_ICONS.L,
    params: []
  },
  {
    op: 'I',
    name: 'Join-Lace',
    category: 'chiral',
    desc: 'Like Lace, but merges adjacent edge triangles across original edges into rhombic bridges.',
    svg: OP_ICONS.I,
    params: []
  },
  {
    op: 'K',
    name: 'Stake',
    category: 'chiral',
    desc: 'Subdivides each face into edge triangles and corner quadrilaterals meeting at the face centroid.',
    svg: OP_ICONS.K,
    params: []
  },
  {
    op: 'r',
    name: 'Reflect',
    category: 'chiral',
    desc: 'Flips chiral handedness (left/right enantiomorph) by reflecting all vertices through the origin.',
    svg: OP_ICONS.r,
    params: []
  },

  // --- SUBDIVIDE & REFINE ---
  {
    op: 'C',
    name: 'Canonical',
    category: 'refine',
    desc: 'Solves for strictly planar faces and midsphere-tangent edges to realize the symmetric canonical form.',
    svg: OP_ICONS.C,
    params: [
      {
        key: 'iter',
        label: 'Max Solver Steps (0 = Auto 150)',
        type: 'int',
        min: 0,
        max: 200,
        step: 5,
        default: 0,
        presets: [
          { label: 'Auto (150)', val: 0 },
          { label: 'Fast (25)', val: 25 },
          { label: 'Medium (60)', val: 60 },
          { label: 'Deep (200)', val: 200 }
        ]
      }
    ],
    getParams: (args = []) => ({
      iter: args.length >= 1 ? Math.max(0, Math.round(args[0])) : 0
    }),
    buildArgs: ({ iter = 0 }) => {
      const it = Math.max(0, Math.round(iter));
      return it <= 1 ? [] : [it];
    }
  },
  {
    op: 'S',
    name: 'Symmetrize',
    category: 'refine',
    desc: 'Enforces the base polyhedron point-group and cellular symmetry to converge face congruence classes without spherical distortion.',
    svg: OP_ICONS.S,
    params: [
      {
        key: 'iter',
        label: 'Refinement Steps (0 = Auto 60)',
        type: 'int',
        min: 0,
        max: 150,
        step: 5,
        default: 0,
        presets: [
          { label: 'Auto (60)', val: 0 },
          { label: 'Fast (20)', val: 20 },
          { label: 'Medium (60)', val: 60 },
          { label: 'Deep (120)', val: 120 }
        ]
      }
    ],
    getParams: (args = []) => ({
      iter: args.length >= 1 ? Math.max(0, Math.round(args[0])) : 0
    }),
    buildArgs: ({ iter = 0 }) => {
      const it = Math.max(0, Math.round(iter));
      return it <= 1 ? [] : [it];
    }
  },
  {
    op: 'A',
    name: 'Adjust',
    category: 'refine',
    desc: 'Fast spherical reciprocation of face centroids to smooth and round out vertex positions.',
    svg: OP_ICONS.A,
    params: [
      {
        key: 'iter',
        label: 'Relaxation Steps (N)',
        type: 'int',
        min: 1,
        max: 50,
        step: 1,
        default: 10,
        presets: [
          { label: '1', val: 1 },
          { label: '5', val: 5 },
          { label: '15', val: 15 },
          { label: '30', val: 30 },
          { label: '40', val: 40 }
        ]
      }
    ],
    getParams: (args = []) => ({
      iter: args.length >= 1 ? Math.max(1, Math.round(args[0])) : 1
    }),
    buildArgs: ({ iter = 1 }) => {
      const it = Math.max(1, Math.round(iter));
      return it === 1 ? [] : [it];
    }
  },
  {
    op: 'u',
    name: 'Subdivide',
    category: 'refine',
    desc: 'Goldberg-Coxeter (m,n) triangular lattice subdivision (for triangle meshes; pair with Cd for fullerenes).',
    svg: OP_ICONS.u,
    defaultArgs: [3],
    params: [
      {
        key: 'm',
        label: 'Grid Step (m)',
        type: 'int',
        min: 1,
        max: 8,
        step: 1,
        default: 3,
        presets: [
          { label: '2', val: 2 },
          { label: '3', val: 3 },
          { label: '4', val: 4 },
          { label: '5', val: 5 }
        ]
      },
      {
        key: 'n',
        label: 'Chiral Twist (n)',
        type: 'int',
        min: 0,
        max: 6,
        step: 1,
        default: 0,
        presets: [
          { label: '0 (Achiral)', val: 0 },
          { label: '1', val: 1 },
          { label: '2', val: 2 },
          { label: '3', val: 3 }
        ]
      }
    ],
    getParams: (args = []) => ({
      m: args.length >= 1 ? Math.max(1, Math.round(args[0])) : 2,
      n: args.length >= 2 ? Math.max(0, Math.round(args[1])) : 0
    }),
    buildArgs: ({ m = 2, n = 0 }) => {
      const mi = Math.max(1, Math.round(m));
      const ni = Math.max(0, Math.round(n));
      if (ni === 0) {
        return mi === 2 ? [] : [mi];
      }
      return [mi, ni];
    }
  },
  {
    op: 'Z',
    name: 'Triangulate',
    category: 'refine',
    desc: 'Splits all non-triangular polygon faces into triangles (enables u subdivision on any mesh).',
    svg: OP_ICONS.Z,
    params: []
  }
];

export const OP_BY_CODE = Object.fromEntries(OP_CATALOG.map(o => [o.op, o]));

// ===================================================================================================
// Recipe Parsing, Serialization & Topology Inspection
// ===================================================================================================

// Format a single { op, args } token into recipe notation
export const formatToken = function ({ op, args }) {
  if (!args || args.length === 0) {
    return op;
  }
  const cleanArgs = args.map(a => roundParam(a));
  if (cleanArgs.length === 1 && cleanArgs[0] >= 0 && Number.isInteger(cleanArgs[0])) {
    return `${op}${cleanArgs[0]}`;
  }
  return `${op}(${cleanArgs.join(',')})`;
};

// Format a compact human-readable badge string for an operator's arguments
export const formatOpBadge = function (op, args = []) {
  if (!args || args.length === 0) return '';
  const clean = args.map(a => roundParam(a));
  if (op === 'n' || op === 'k' || op === 'x' || op === 'l') {
    const faceStr = clean[0] === 0 ? 'all' : `${clean[0]}g`;
    if (clean.length === 1) return faceStr;
    return `${faceStr}, ${clean.slice(1).join(', ')}`;
  }
  if (op === 't') {
    return clean[0] === 0 ? '' : `deg ${clean[0]}`;
  }
  return clean.join(', ');
};

// Parse a raw recipe string into { ops: [{ op, args }, ...], base: { op, args }, extraSpecs: [...] }
export const parseRecipeToChain = function (rawSpec) {
  const trimmed = (rawSpec || '').trim();
  const parts = trimmed ? trimmed.split(/\s+/g).slice(0, 2) : ['D'];
  const primary = parts[0] || 'D';
  const extraSpecs = parts.slice(1);

  let tokens = null;
  try {
    tokens = parseOpList(primary);
  } catch (e) {
    try {
      const rewritten = rewriteLegacyRecipe(primary);
      tokens = parseOpList(rewritten);
    } catch (e2) {
      tokens = null;
    }
  }

  if (!Array.isArray(tokens) || tokens.length === 0) {
    return {
      ops: [],
      base: { op: 'D', args: [] },
      extraSpecs
    };
  }

  const last = tokens[tokens.length - 1];
  const baseOp = last.op in BASE_BY_CODE ? last.op : 'D';
  const baseDef = BASE_BY_CODE[baseOp];
  let baseArgs = Array.isArray(last.args) ? [...last.args] : [];
  if (baseDef.defaultArgs && baseArgs.length === 0) {
    baseArgs = [...baseDef.defaultArgs];
  }

  const prefixOps = tokens.slice(0, -1).filter(t => t.op in OP_BY_CODE).map(t => ({
    op: t.op,
    args: Array.isArray(t.args) ? [...t.args] : []
  }));

  return {
    ops: prefixOps,
    base: { op: baseOp, args: baseArgs },
    extraSpecs
  };
};

// Serialize a chain { ops, base, extraSpecs } back into a recipe string
export const serializeChainToRecipe = function (chain) {
  const opStr = (chain.ops || []).map(formatToken).join('');
  const baseStr = formatToken(chain.base || { op: 'D', args: [] });
  const primary = `${opStr}${baseStr}`;
  if (Array.isArray(chain.extraSpecs) && chain.extraSpecs.length > 0) {
    return [primary, ...chain.extraSpecs].join(' ');
  }
  return primary;
};

// Inspect the intermediate polyhedron entering step `opIndex` so the parameter inspector
// can offer exact pills for the polygon face sizes and vertex degrees present on the mesh.
let cachedTopoSpec = null;
let cachedTopoInfo = null;

export const inspectChainStepTopology = function (chain, opIndex) {
  const suffixChain = {
    ops: (chain.ops || []).slice(opIndex + 1),
    base: chain.base
  };
  const suffixSpec = serializeChainToRecipe(suffixChain);
  if (suffixSpec === cachedTopoSpec && cachedTopoInfo) {
    return cachedTopoInfo;
  }

  try {
    const poly = generatePoly(suffixSpec);
    const faceSizeCounts = new Map();
    const vertDegArr = new Array(poly.vertices.length).fill(0);

    for (const f of poly.faces) {
      const len = f.length;
      faceSizeCounts.set(len, (faceSizeCounts.get(len) || 0) + 1);
      for (const v of f) {
        vertDegArr[v]++;
      }
    }

    const vertDegCounts = new Map();
    for (const d of vertDegArr) {
      if (d >= 3) {
        vertDegCounts.set(d, (vertDegCounts.get(d) || 0) + 1);
      }
    }

    const faceSizes = Array.from(faceSizeCounts.keys()).sort((a, b) => a - b);
    const vertDegrees = Array.from(vertDegCounts.keys()).sort((a, b) => a - b);
    const allTriangles = faceSizes.length === 1 && faceSizes[0] === 3;

    cachedTopoSpec = suffixSpec;
    cachedTopoInfo = {
      suffixSpec,
      numFaces: poly.faces.length,
      numVertices: poly.vertices.length,
      faceSizeCounts,
      faceSizes,
      vertDegCounts,
      vertDegrees,
      allTriangles
    };
    return cachedTopoInfo;
  } catch (e) {
    return {
      suffixSpec,
      numFaces: 0,
      numVertices: 0,
      faceSizeCounts: new Map(),
      faceSizes: [3, 4, 5, 6],
      vertDegCounts: new Map(),
      vertDegrees: [3, 4, 5],
      allTriangles: false
    };
  }
};

// ===================================================================================================
// Interactive Recipe Chain & Workbench UI Controller
// ===================================================================================================

export const initRecipeUI = function ({ onApplySpec, getCurrentSpec }) {
  const chainRowEl = document.getElementById('recipe-chain-row');
  const workbenchEl = document.getElementById('recipe-workbench');
  const builderWrapEl = document.getElementById('recipe-builder');
  const codeBadgeEl = document.getElementById('recipe-code-badge');
  const specInputEl = document.getElementById('spec');

  if (!chainRowEl || !workbenchEl) {
    return { syncFromSpec: () => {} };
  }

  let currentChain = parseRecipeToChain(getCurrentSpec ? getCurrentSpec() : 'D');
  // Workbench state:
  // mode: null | 'add-op' | 'edit-op' | 'edit-base'
  // selectedOpIndex: integer index in currentChain.ops when mode === 'edit-op'
  // showSwapPicker: boolean (when in 'edit-op' on a parameterized op, whether to also show swap grid)
  // activeCategory: 'all' | 'core' | 'sculpt' | 'chiral' | 'refine'
  let wbState = {
    mode: null,
    selectedOpIndex: -1,
    insertAtIndex: 0,
    showSwapPicker: false,
    activeCategory: 'all'
  };
  let isTextMode = false;

  // Commit chain mutations -> update recipe string & redraw polyhedron
  const commitChain = function ({ rebuildChain = true, rebuildWorkbench = true } = {}) {
    const nextSpec = serializeChainToRecipe(currentChain);
    if (codeBadgeEl) {
      codeBadgeEl.textContent = nextSpec.split(/\s+/g)[0];
    }
    if (rebuildChain) {
      renderChainRow();
    }
    if (rebuildWorkbench) {
      renderWorkbench();
    }
    onApplySpec(nextSpec, { fromVisualBuilder: true });
  };

  // Toggle between Visual Builder mode and Raw Text Box mode
  const setTextMode = function (nextTextMode, focusInput = false) {
    isTextMode = Boolean(nextTextMode);
    if (specInputEl) {
      if (isTextMode) {
        specInputEl.removeAttribute('hidden');
        if (focusInput) {
          specInputEl.focus();
          specInputEl.select();
        }
      } else {
        specInputEl.setAttribute('hidden', '');
      }
    }
    if (codeBadgeEl) {
      if (isTextMode) {
        codeBadgeEl.setAttribute('hidden', '');
      } else {
        codeBadgeEl.removeAttribute('hidden');
      }
    }
    if (builderWrapEl) {
      if (isTextMode) {
        builderWrapEl.setAttribute('hidden', '');
      } else {
        builderWrapEl.removeAttribute('hidden');
      }
    }
  };

  // Sync visual UI when spec is changed externally (preset dropdown, EXAMPLE, RANDOM, or raw text box)
  const syncFromSpec = function (specStr) {
    currentChain = parseRecipeToChain(specStr);
    if (codeBadgeEl) {
      codeBadgeEl.textContent = (specStr || '').trim().split(/\s+/g)[0];
    }
    if (isTextMode) {
      setTextMode(false);
    }

    // If an op was selected that now has parameters, keep workbench coherent
    if (wbState.mode === 'edit-op') {
      if (wbState.selectedOpIndex >= currentChain.ops.length) {
        if (currentChain.ops.length > 0 && OP_BY_CODE[currentChain.ops[0].op]?.params?.length > 0) {
          wbState.selectedOpIndex = 0;
        } else {
          wbState.mode = null;
          wbState.selectedOpIndex = -1;
        }
      }
    }

    renderChainRow();
    renderWorkbench();
  };

  if (codeBadgeEl) {
    codeBadgeEl.addEventListener('click', function () {
      setTextMode(true, true);
    });
  }

  // Return to visual operator UI when pressing Enter, Escape, or blurring #spec
  const commitTextInputAndExit = function () {
    if (!isTextMode) return;
    const val = (specInputEl.value || '').trim();
    setTextMode(false);
    if (!val || onApplySpec(val) === false) {
      specInputEl.value = serializeChainToRecipe(currentChain);
    }
  };

  if (specInputEl) {
    specInputEl.addEventListener('keydown', function (e) {
      if (e.key === 'Enter') {
        e.preventDefault();
        commitTextInputAndExit();
      } else if (e.key === 'Escape') {
        e.preventDefault();
        specInputEl.value = serializeChainToRecipe(currentChain);
        setTextMode(false);
      }
    });

    specInputEl.addEventListener('blur', function () {
      commitTextInputAndExit();
    });
  }

  // ---------------------------------------------------------------------------
  // 1. Render the Growing [op][op][op][base] Chain Strip
  // ---------------------------------------------------------------------------
  const renderChainRow = function () {
    chainRowEl.innerHTML = '';

    const strip = document.createElement('div');
    strip.className = 'recipe-chain-strip';

    // [+ Op] Prepend Operator Button at the left of the chain
    const addBtn = document.createElement('button');
    addBtn.type = 'button';
    addBtn.className = 'chain-add-op-btn';
    if (wbState.mode === 'add-op' && wbState.insertAtIndex === 0) {
      addBtn.classList.add('active');
    }
    addBtn.title = 'Add a polyhedron operator to the front of the recipe chain';
    addBtn.innerHTML = `<span class="add-plus">+</span><span>op</span>`;
    addBtn.addEventListener('click', function () {
      if (wbState.mode === 'add-op' && wbState.insertAtIndex === 0) {
        wbState.mode = null;
      } else {
        wbState.mode = 'add-op';
        wbState.insertAtIndex = 0;
        wbState.selectedOpIndex = -1;
      }
      renderChainRow();
      renderWorkbench();
    });
    strip.appendChild(addBtn);

    // Operator Chips [op_0] [op_1] ...
    const opsContainer = document.createElement('div');
    opsContainer.className = 'chain-ops-list';

    currentChain.ops.forEach((opItem, idx) => {
      const opDef = OP_BY_CODE[opItem.op] || {
        op: opItem.op,
        name: opItem.op,
        svg: '',
        params: []
      };
      const hasParams = Array.isArray(opDef.params) && opDef.params.length > 0;
      const badgeText = formatOpBadge(opItem.op, opItem.args);
      const isSelected = wbState.mode === 'edit-op' && wbState.selectedOpIndex === idx;

      const chip = document.createElement('div');
      chip.className = 'chain-chip chain-op-chip';
      if (isSelected) chip.classList.add('selected');
      if (hasParams) chip.classList.add('has-params');
      chip.dataset.opIndex = String(idx);
      chip.title = `${opDef.op} — ${opDef.name}${badgeText ? ` (${badgeText})` : ''}: ${opDef.desc || ''}\nClick to ${hasParams ? 'adjust parameters or ' : ''}change operator • Drag to reorder`;

      const mainBtn = document.createElement('button');
      mainBtn.type = 'button';
      mainBtn.className = 'chain-chip-main';
      mainBtn.innerHTML = `
        <span class="chip-icon">${opDef.svg}</span>
        <span class="chip-text">
          <span class="chip-code">${opDef.op}</span>
          <span class="chip-name">${opDef.name}</span>
        </span>
        ${badgeText
          ? `<span class="chip-param-badge">${badgeText}</span>`
          : (hasParams ? `<span class="chip-param-dot" title="Has adjustable parameters">&#9881;&#xFE0E;</span>` : '')}
      `;

      let suppressClick = false;

      mainBtn.addEventListener('click', function (e) {
        if (suppressClick) {
          e.preventDefault();
          e.stopPropagation();
          suppressClick = false;
          return;
        }
        if (wbState.mode === 'edit-op' && wbState.selectedOpIndex === idx) {
          wbState.mode = null;
          wbState.selectedOpIndex = -1;
        } else {
          wbState.mode = 'edit-op';
          wbState.selectedOpIndex = idx;
          wbState.showSwapPicker = !hasParams;
        }
        renderChainRow();
        renderWorkbench();
      });

      // Remove (×) button on chip
      const delBtn = document.createElement('button');
      delBtn.type = 'button';
      delBtn.className = 'chain-chip-remove';
      delBtn.title = `Remove ${opDef.name} (${opDef.op})`;
      delBtn.innerHTML = '&times;';
      delBtn.addEventListener('click', function (e) {
        e.stopPropagation();
        currentChain.ops.splice(idx, 1);
        if (wbState.mode === 'edit-op') {
          if (wbState.selectedOpIndex === idx) {
            wbState.mode = null;
            wbState.selectedOpIndex = -1;
          } else if (wbState.selectedOpIndex > idx) {
            wbState.selectedOpIndex--;
          }
        }
        commitChain();
      });

      // Pointer drag-to-reorder across operator chips
      chip.addEventListener('pointerdown', function (e) {
        if (e.button !== 0 || e.target.closest('.chain-chip-remove')) return;
        const startX = e.clientX;
        const startY = e.clientY;
        let didDrag = false;

        const swapAdjacent = function (fromIdx, toIdx, targetChip, insertBeforeNode) {
          const [movedOp] = currentChain.ops.splice(fromIdx, 1);
          currentChain.ops.splice(toIdx, 0, movedOp);
          if (wbState.mode === 'edit-op') {
            if (wbState.selectedOpIndex === fromIdx) {
              wbState.selectedOpIndex = toIdx;
            } else if (fromIdx < wbState.selectedOpIndex && toIdx >= wbState.selectedOpIndex) {
              wbState.selectedOpIndex--;
            } else if (fromIdx > wbState.selectedOpIndex && toIdx <= wbState.selectedOpIndex) {
              wbState.selectedOpIndex++;
            }
          }
          opsContainer.insertBefore(chip, insertBeforeNode);
          // Do NOT rebuild chainRowEl during drag, or opsContainer becomes detached!
          commitChain({ rebuildChain: false, rebuildWorkbench: false });
        };

        const onPointerMove = function (moveEvt) {
          const dist = Math.hypot(moveEvt.clientX - startX, moveEvt.clientY - startY);
          if (!didDrag && dist > 5) {
            didDrag = true;
            suppressClick = true;
            chip.classList.add('chip-dragging');
          }
          if (!didDrag) return;

          const children = Array.from(opsContainer.querySelectorAll('.chain-op-chip'));
          const fromIdx = children.indexOf(chip);
          if (fromIdx === -1) return;

          const chipRect = chip.getBoundingClientRect();

          // Check left neighbor
          if (fromIdx > 0) {
            const prevChip = children[fromIdx - 1];
            const prevRect = prevChip.getBoundingClientRect();
            const leftThreshold = prevRect.right - Math.max(prevRect.width * 0.5, prevRect.width - (chipRect.width * 0.5));
            if (moveEvt.clientX < leftThreshold) {
              swapAdjacent(fromIdx, fromIdx - 1, prevChip, prevChip);
              return;
            }
          }

          // Check right neighbor
          if (fromIdx < children.length - 1) {
            const nextChip = children[fromIdx + 1];
            const nextRect = nextChip.getBoundingClientRect();
            const rightThreshold = nextRect.left + Math.max(nextRect.width * 0.5, nextRect.width - (chipRect.width * 0.5));
            if (moveEvt.clientX > rightThreshold) {
              swapAdjacent(fromIdx, fromIdx + 1, nextChip, nextChip.nextSibling);
            }
          }
        };

        const onPointerUp = function () {
          window.removeEventListener('pointermove', onPointerMove);
          window.removeEventListener('pointerup', onPointerUp);
          chip.classList.remove('chip-dragging');
          if (didDrag) {
            renderChainRow();
            renderWorkbench();
            setTimeout(() => { suppressClick = false; }, 50);
          }
        };

        window.addEventListener('pointermove', onPointerMove);
        window.addEventListener('pointerup', onPointerUp);
      });

      chip.appendChild(mainBtn);
      chip.appendChild(delBtn);
      opsContainer.appendChild(chip);
    });

    strip.appendChild(opsContainer);

    // Subtle directional arrow showing operators act on the base seed
    const arrowEl = document.createElement('span');
    arrowEl.className = 'chain-seed-arrow';
    arrowEl.title = 'Operators apply from right to left starting from the base polyhedron';
    arrowEl.innerHTML = '&#9666;';
    strip.appendChild(arrowEl);

    // Base Seed Chip [base] at the right end of the chain
    const baseOp = currentChain.base.op;
    const baseArgs = currentChain.base.args || [];
    const baseDef = BASE_BY_CODE[baseOp] || BASE_BY_CODE.D;
    const baseParamSpec = baseDef.params && baseDef.params[0];
    const baseN = baseArgs.length >= 1 ? Math.round(baseArgs[0]) : (baseParamSpec ? baseParamSpec.default : null);

    let baseDisplayLabel = baseDef.name;
    let baseCodeDisplay = baseOp;
    if (baseOp === 'J' && baseN) {
      baseCodeDisplay = `J${baseN}`;
      const jName = JOHNSON_NAMES[baseN] || `Johnson #${baseN}`;
      baseDisplayLabel = jName.length > 22 ? jName.slice(0, 20) + '…' : jName;
    } else if (baseN !== null) {
      baseCodeDisplay = `${baseOp}${baseN}`;
      baseDisplayLabel = `${baseN}-${baseDef.shortName}`;
    }

    const baseChip = document.createElement('div');
    baseChip.className = 'chain-chip chain-base-chip';
    if (wbState.mode === 'edit-base') {
      baseChip.classList.add('selected');
    }
    baseChip.title = `Base seed: ${baseCodeDisplay} (${baseDef.name}${baseOp === 'J' && JOHNSON_NAMES[baseN] ? ' — ' + JOHNSON_NAMES[baseN] : ''})\nClick to change base geometry${baseParamSpec ? ' or adjust N' : ''}`;

    const baseMainBtn = document.createElement('button');
    baseMainBtn.type = 'button';
    baseMainBtn.className = 'chain-chip-main';
    baseMainBtn.innerHTML = `
      <span class="chip-icon">${baseDef.svg}</span>
      <span class="chip-text">
        <span class="chip-code">${baseCodeDisplay}</span>
        <span class="chip-name">${baseDisplayLabel}</span>
      </span>
      <span class="chip-caret">&#9662;</span>
    `;
    baseMainBtn.addEventListener('click', function () {
      if (wbState.mode === 'edit-base') {
        wbState.mode = null;
      } else {
        wbState.mode = 'edit-base';
        wbState.selectedOpIndex = -1;
      }
      renderChainRow();
      renderWorkbench();
    });
    baseChip.appendChild(baseMainBtn);

    // Inline quick [-][+] steppers on parameterized base chips (P, A, Y, U, V, J)
    if (baseParamSpec && baseN !== null) {
      const stepWrap = document.createElement('div');
      stepWrap.className = 'base-inline-stepper';

      const minusBtn = document.createElement('button');
      minusBtn.type = 'button';
      minusBtn.className = 'base-step-btn';
      minusBtn.title = `Decrease ${baseParamSpec.label}`;
      minusBtn.textContent = '−';
      minusBtn.disabled = baseN <= baseParamSpec.min;
      minusBtn.addEventListener('click', function (e) {
        e.stopPropagation();
        const nextN = Math.max(baseParamSpec.min, baseN - 1);
        currentChain.base.args = [nextN];
        commitChain();
      });

      const plusBtn = document.createElement('button');
      plusBtn.type = 'button';
      plusBtn.className = 'base-step-btn';
      plusBtn.title = `Increase ${baseParamSpec.label}`;
      plusBtn.textContent = '+';
      plusBtn.disabled = baseN >= baseParamSpec.max;
      plusBtn.addEventListener('click', function (e) {
        e.stopPropagation();
        const nextN = Math.min(baseParamSpec.max, baseN + 1);
        currentChain.base.args = [nextN];
        commitChain();
      });

      stepWrap.appendChild(minusBtn);
      stepWrap.appendChild(plusBtn);
      baseChip.appendChild(stepWrap);
    }

    strip.appendChild(baseChip);

    // Subtle "clear ops" button if there are 2+ operators
    if (currentChain.ops.length >= 2) {
      const clearBtn = document.createElement('button');
      clearBtn.type = 'button';
      clearBtn.className = 'chain-clear-btn';
      clearBtn.title = 'Clear all operators back to the base seed polyhedron';
      clearBtn.textContent = 'reset ops';
      clearBtn.addEventListener('click', function () {
        currentChain.ops = [];
        if (wbState.mode === 'edit-op') {
          wbState.mode = null;
          wbState.selectedOpIndex = -1;
        }
        commitChain();
      });
      strip.appendChild(clearBtn);
    }

    chainRowEl.appendChild(strip);
  };

  // ---------------------------------------------------------------------------
  // 2. Render the Contextual Workbench (Parameter Sliders / Op Picker / Base Picker)
  // ---------------------------------------------------------------------------
  const renderWorkbench = function () {
    if (!wbState.mode) {
      workbenchEl.setAttribute('hidden', '');
      workbenchEl.innerHTML = '';
      return;
    }

    workbenchEl.removeAttribute('hidden');
    workbenchEl.innerHTML = '';

    if (wbState.mode === 'edit-base') {
      renderBasePickerWorkbench(workbenchEl);
    } else if (wbState.mode === 'add-op') {
      renderOpPickerWorkbench(workbenchEl, { isSwap: false });
    } else if (wbState.mode === 'edit-op') {
      renderOpInspectorWorkbench(workbenchEl);
    }
  };

  // --- A. Base Polyhedron Picker & Base Parameter Controls ---
  const renderBasePickerWorkbench = function (container) {
    const curBase = currentChain.base;
    const curBaseDef = BASE_BY_CODE[curBase.op] || BASE_BY_CODE.D;

    // Header
    const header = document.createElement('div');
    header.className = 'wb-header';
    header.innerHTML = `
      <div class="wb-title">
        <span class="wb-title-icon">${curBaseDef.svg}</span>
        <strong>Base Polyhedron:</strong>
        <span>${curBaseDef.name} (${formatToken(curBase)})</span>
        <span class="wb-subtitle">&mdash; ${curBaseDef.summary}</span>
      </div>
    `;
    const closeBtn = document.createElement('button');
    closeBtn.type = 'button';
    closeBtn.className = 'wb-close-btn';
    closeBtn.title = 'Close panel';
    closeBtn.innerHTML = '&times;';
    closeBtn.addEventListener('click', function () {
      wbState.mode = null;
      renderChainRow();
      renderWorkbench();
    });
    header.appendChild(closeBtn);
    container.appendChild(header);

    // Grid of all 11 Base Seeds
    const grid = document.createElement('div');
    grid.className = 'wb-base-grid';

    BASE_CATALOG.forEach(b => {
      const btn = document.createElement('button');
      btn.type = 'button';
      btn.className = 'wb-card wb-base-card';
      if (b.op === curBase.op) btn.classList.add('active');
      btn.title = `${b.name} (${b.op}): ${b.summary}`;
      btn.innerHTML = `
        <span class="wb-card-icon">${b.svg}</span>
        <span class="wb-card-info">
          <span class="wb-card-code">${b.op}${b.defaultArgs ? '<i>N</i>' : ''}</span>
          <span class="wb-card-name">${b.shortName}</span>
        </span>
      `;
      btn.addEventListener('click', function () {
        if (curBase.op !== b.op) {
          let nextArgs = [];
          if (b.defaultArgs) {
            // Preserve current N if switching among P, A, Y, U, V
            const prevN = curBase.args && curBase.args[0];
            if (b.op !== 'J' && curBase.op !== 'J' && prevN >= b.params[0].min && prevN <= b.params[0].max) {
              nextArgs = [prevN];
            } else {
              nextArgs = [...b.defaultArgs];
            }
          }
          currentChain.base = { op: b.op, args: nextArgs };
          commitChain();
        }
      });
      grid.appendChild(btn);
    });
    container.appendChild(grid);

    // Live parameter bar if the selected base takes N (P, A, Y, U, V, or J)
    if (curBaseDef.params && curBaseDef.params.length > 0) {
      const paramSpec = curBaseDef.params[0];
      const curN = curBase.args && curBase.args.length > 0 ? Math.round(curBase.args[0]) : paramSpec.default;

      const paramBox = document.createElement('div');
      paramBox.className = 'wb-param-section';

      if (paramSpec.type === 'johnson') {
        // Special rich selector + slider + featured chips for Johnson Solids (J1 - J92)
        const row1 = document.createElement('div');
        row1.className = 'wb-param-row';

        const lbl = document.createElement('label');
        lbl.className = 'wb-param-label';
        lbl.textContent = 'Solid:';
        row1.appendChild(lbl);

        // Select dropdown with all 92 named Johnson solids
        const selectEl = document.createElement('select');
        selectEl.className = 'palette-select wb-johnson-select';
        for (let j = 1; j <= 92; j++) {
          const opt = document.createElement('option');
          opt.value = String(j);
          opt.textContent = `J${j} — ${JOHNSON_NAMES[j]}`;
          if (j === curN) opt.selected = true;
          selectEl.appendChild(opt);
        }

        // Slider 1..92
        const sliderEl = document.createElement('input');
        sliderEl.type = 'range';
        sliderEl.className = 'wb-slider';
        sliderEl.min = '1';
        sliderEl.max = '92';
        sliderEl.step = '1';
        sliderEl.value = String(curN);

        const applyJohnsonN = function (val, rebuild = false) {
          const clamped = Math.max(1, Math.min(92, Math.round(Number(val) || 1)));
          currentChain.base.args = [clamped];
          selectEl.value = String(clamped);
          sliderEl.value = String(clamped);
          featuredWrap.querySelectorAll('.wb-pill').forEach(p => {
            p.classList.toggle('active', Number(p.dataset.jid) === clamped);
          });
          commitChain({ rebuildWorkbench: rebuild });
        };

        selectEl.addEventListener('change', () => applyJohnsonN(selectEl.value, false));
        sliderEl.addEventListener('input', () => applyJohnsonN(sliderEl.value, false));

        row1.appendChild(selectEl);
        row1.appendChild(sliderEl);
        paramBox.appendChild(row1);

        // Featured Johnson solid quick-pills
        const featuredWrap = document.createElement('div');
        featuredWrap.className = 'wb-param-row wb-featured-johnsons';
        const featLbl = document.createElement('span');
        featLbl.className = 'wb-param-sublabel';
        featLbl.textContent = 'Highlights:';
        featuredWrap.appendChild(featLbl);

        FEATURED_JOHNSONS.forEach(({ id, label }) => {
          const pill = document.createElement('button');
          pill.type = 'button';
          pill.className = 'wb-pill';
          pill.dataset.jid = String(id);
          if (id === curN) pill.classList.add('active');
          pill.title = `J${id}: ${JOHNSON_NAMES[id]}`;
          pill.textContent = label;
          pill.addEventListener('click', () => applyJohnsonN(id, false));
          featuredWrap.appendChild(pill);
        });
        paramBox.appendChild(featuredWrap);
      } else {
        // N-sided polygon family control (P, A, Y, U, V)
        const row = document.createElement('div');
        row.className = 'wb-param-row';

        const lbl = document.createElement('label');
        lbl.className = 'wb-param-label';
        lbl.textContent = paramSpec.label;
        row.appendChild(lbl);

        const pillsWrap = document.createElement('div');
        pillsWrap.className = 'wb-pills-group';

        const sliderEl = document.createElement('input');
        sliderEl.type = 'range';
        sliderEl.className = 'wb-slider';
        sliderEl.min = String(paramSpec.min);
        sliderEl.max = String(paramSpec.max);
        sliderEl.step = '1';
        sliderEl.value = String(curN);

        const numEl = document.createElement('input');
        numEl.type = 'number';
        numEl.className = 'wb-num-input';
        numEl.min = String(paramSpec.min);
        numEl.max = String(paramSpec.max);
        numEl.step = '1';
        numEl.value = String(curN);

        const applyFamilyN = function (val) {
          const clamped = Math.max(paramSpec.min, Math.min(paramSpec.max, Math.round(Number(val) || paramSpec.default)));
          currentChain.base.args = [clamped];
          sliderEl.value = String(clamped);
          numEl.value = String(clamped);
          pillsWrap.querySelectorAll('.wb-pill').forEach(p => {
            p.classList.toggle('active', Number(p.dataset.val) === clamped);
          });
          commitChain({ rebuildWorkbench: false });
        };

        (paramSpec.presets || []).forEach(pVal => {
          const pill = document.createElement('button');
          pill.type = 'button';
          pill.className = 'wb-pill';
          pill.dataset.val = String(pVal);
          if (pVal === curN) pill.classList.add('active');
          pill.textContent = `${pVal}-gon`;
          pill.addEventListener('click', () => applyFamilyN(pVal));
          pillsWrap.appendChild(pill);
        });

        sliderEl.addEventListener('input', () => applyFamilyN(sliderEl.value));
        numEl.addEventListener('change', () => applyFamilyN(numEl.value));

        row.appendChild(pillsWrap);
        row.appendChild(sliderEl);
        row.appendChild(numEl);
        paramBox.appendChild(row);
      }

      container.appendChild(paramBox);
    }
  };

  // --- B. Operator Inspector (Live Parameter Sliders + Operator Switcher) ---
  const renderOpInspectorWorkbench = function (container) {
    const idx = wbState.selectedOpIndex;
    const opItem = currentChain.ops[idx];
    if (!opItem) {
      wbState.mode = null;
      workbenchEl.setAttribute('hidden', '');
      return;
    }

    const opDef = OP_BY_CODE[opItem.op] || {
      op: opItem.op,
      name: opItem.op,
      desc: '',
      svg: '',
      params: []
    };
    const hasParams = Array.isArray(opDef.params) && opDef.params.length > 0;
    const topoInfo = inspectChainStepTopology(currentChain, idx);

    // Header bar
    const header = document.createElement('div');
    header.className = 'wb-header';

    const titleWrap = document.createElement('div');
    titleWrap.className = 'wb-title';
    titleWrap.innerHTML = `
      <span class="wb-title-icon">${opDef.svg}</span>
      <strong><code class="wb-op-code">${opDef.op}</code> ${opDef.name}</strong>
      ${opDef.equiv ? `<span class="wb-equiv-tag">=${opDef.equiv}</span>` : ''}
      <span class="wb-subtitle">&mdash; ${opDef.desc}</span>
    `;
    header.appendChild(titleWrap);

    const actionsWrap = document.createElement('div');
    actionsWrap.className = 'wb-header-actions';

    // If this operator has parameters, provide a toggle button to swap operator type
    if (hasParams) {
      const swapToggleBtn = document.createElement('button');
      swapToggleBtn.type = 'button';
      swapToggleBtn.className = 'wb-action-btn';
      if (wbState.showSwapPicker) swapToggleBtn.classList.add('active');
      swapToggleBtn.textContent = wbState.showSwapPicker ? 'Hide Op List' : 'Swap Op ▾';
      swapToggleBtn.title = 'Replace this operator with a different operator';
      swapToggleBtn.addEventListener('click', function () {
        wbState.showSwapPicker = !wbState.showSwapPicker;
        renderWorkbench();
      });
      actionsWrap.appendChild(swapToggleBtn);
    }

    // "+ Insert Left" button to insert a new operator right before this one
    const insertLeftBtn = document.createElement('button');
    insertLeftBtn.type = 'button';
    insertLeftBtn.className = 'wb-action-btn';
    insertLeftBtn.textContent = '+ Insert Left';
    insertLeftBtn.title = 'Insert a new operator to the left of this step';
    insertLeftBtn.addEventListener('click', function () {
      wbState.mode = 'add-op';
      wbState.insertAtIndex = idx;
      wbState.selectedOpIndex = -1;
      renderChainRow();
      renderWorkbench();
    });
    actionsWrap.appendChild(insertLeftBtn);

    // Delete button
    const delBtn = document.createElement('button');
    delBtn.type = 'button';
    delBtn.className = 'wb-action-btn wb-danger-btn';
    delBtn.textContent = 'Delete';
    delBtn.title = 'Remove this operator from the recipe';
    delBtn.addEventListener('click', function () {
      currentChain.ops.splice(idx, 1);
      wbState.mode = null;
      wbState.selectedOpIndex = -1;
      commitChain();
    });
    actionsWrap.appendChild(delBtn);

    // Close button
    const closeBtn = document.createElement('button');
    closeBtn.type = 'button';
    closeBtn.className = 'wb-close-btn';
    closeBtn.title = 'Close panel';
    closeBtn.innerHTML = '&times;';
    closeBtn.addEventListener('click', function () {
      wbState.mode = null;
      wbState.selectedOpIndex = -1;
      renderChainRow();
      renderWorkbench();
    });
    actionsWrap.appendChild(closeBtn);

    header.appendChild(actionsWrap);
    container.appendChild(header);

    // Live Parameter Sliders & Controls (if operator accepts parameters)
    if (hasParams && opDef.getParams && opDef.buildArgs) {
      const paramBox = document.createElement('div');
      paramBox.className = 'wb-param-section';

      const currentParams = opDef.getParams(opItem.args);

      const updateOpParam = function (key, newVal) {
        currentParams[key] = newVal;
        opItem.args = opDef.buildArgs(currentParams);
        // Commit without rebuilding workbench DOM so active slider drag stays smooth!
        commitChain({ rebuildWorkbench: false });
      };

      opDef.params.forEach(pSpec => {
        const row = document.createElement('div');
        row.className = 'wb-param-row';

        const lbl = document.createElement('label');
        lbl.className = 'wb-param-label';
        lbl.textContent = pSpec.label + ':';
        row.appendChild(lbl);

        const curVal = currentParams[pSpec.key];

        if (pSpec.type === 'face_sides' || pSpec.type === 'vert_degree') {
          // Dynamic Topology-Aware Pills (shows exact N-gons or vertex degrees present on input mesh!)
          const isFace = pSpec.type === 'face_sides';
          const availableSizes = isFace ? topoInfo.faceSizes : topoInfo.vertDegrees;
          const countsMap = isFace ? topoInfo.faceSizeCounts : topoInfo.vertDegCounts;

          const pillsWrap = document.createElement('div');
          pillsWrap.className = 'wb-pills-group';

          const numEl = document.createElement('input');
          numEl.type = 'number';
          numEl.className = 'wb-num-input';
          numEl.min = '0';
          numEl.max = String(pSpec.max || 24);
          numEl.step = '1';
          numEl.value = String(curVal);
          numEl.title = isFace ? '0 = All faces, or specify N-gon side count' : '0 = All vertices, or specify vertex degree N';

          const setTargetN = function (val) {
            const nVal = Math.max(0, Math.round(Number(val) || 0));
            numEl.value = String(nVal);
            pillsWrap.querySelectorAll('.wb-pill').forEach(p => {
              p.classList.toggle('active', Number(p.dataset.val) === nVal);
            });
            updateOpParam(pSpec.key, nVal);
          };

          // "All (0)" pill
          const allPill = document.createElement('button');
          allPill.type = 'button';
          allPill.className = 'wb-pill';
          allPill.dataset.val = '0';
          if (curVal === 0) allPill.classList.add('active');
          allPill.textContent = isFace ? `All faces (${topoInfo.numFaces})` : `All vertices (${topoInfo.numVertices})`;
          allPill.addEventListener('click', () => setTargetN(0));
          pillsWrap.appendChild(allPill);

          // Pills for each actual face size or vertex degree present on the mesh at this step
          const pillValues = new Set(availableSizes);
          if (curVal > 0) pillValues.add(curVal);

          Array.from(pillValues).sort((a, b) => a - b).forEach(sz => {
            const count = countsMap.get(sz) || 0;
            const pill = document.createElement('button');
            pill.type = 'button';
            pill.className = 'wb-pill';
            pill.dataset.val = String(sz);
            if (curVal === sz) pill.classList.add('active');
            if (count === 0) pill.classList.add('wb-pill-empty');
            pill.textContent = isFace
              ? `${sz}-gon${count ? ` (${count})` : ' (none)'}`
              : `deg ${sz}${count ? ` (${count})` : ' (none)'}`;
            pill.title = count > 0
              ? `Apply only to the ${count} ${isFace ? `${sz}-sided faces` : `degree-${sz} vertices`} on this mesh`
              : `No ${isFace ? `${sz}-sided faces` : `degree-${sz} vertices`} exist at this step`;
            pill.addEventListener('click', () => setTargetN(sz));
            pillsWrap.appendChild(pill);
          });

          numEl.addEventListener('change', () => setTargetN(numEl.value));

          row.appendChild(pillsWrap);
          row.appendChild(numEl);
        } else {
          // Continuous Float or Integer Slider + Numeric Input + Quick Presets
          const isFloat = pSpec.type === 'float';

          const sliderEl = document.createElement('input');
          sliderEl.type = 'range';
          sliderEl.className = 'wb-slider';
          sliderEl.min = String(pSpec.min);
          sliderEl.max = String(pSpec.max);
          sliderEl.step = String(pSpec.step);
          sliderEl.value = String(curVal);

          const numEl = document.createElement('input');
          numEl.type = 'number';
          numEl.className = 'wb-num-input';
          numEl.min = String(pSpec.min);
          numEl.max = String(pSpec.max);
          numEl.step = String(pSpec.step);
          numEl.value = String(curVal);

          const presetsWrap = document.createElement('div');
          presetsWrap.className = 'wb-pills-group';

          const applyNumericVal = function (rawVal) {
            let v = Number(rawVal);
            if (!Number.isFinite(v)) v = pSpec.default;
            v = isFloat ? roundParam(v) : Math.round(v);
            sliderEl.value = String(v);
            numEl.value = String(v);
            presetsWrap.querySelectorAll('.wb-pill').forEach(p => {
              p.classList.toggle('active', Math.abs(Number(p.dataset.val) - v) < 1e-5);
            });
            updateOpParam(pSpec.key, v);
          };

          sliderEl.addEventListener('input', () => applyNumericVal(sliderEl.value));
          numEl.addEventListener('change', () => applyNumericVal(numEl.value));
          numEl.addEventListener('input', () => {
            const parsed = Number(numEl.value);
            if (Number.isFinite(parsed) && numEl.value.trim() !== '' && numEl.value !== '-') {
              applyNumericVal(parsed);
            }
          });

          row.appendChild(sliderEl);
          row.appendChild(numEl);

          if (Array.isArray(pSpec.presets) && pSpec.presets.length > 0) {
            pSpec.presets.forEach(pr => {
              const pill = document.createElement('button');
              pill.type = 'button';
              pill.className = 'wb-pill wb-preset-pill';
              pill.dataset.val = String(pr.val);
              if (Math.abs(pr.val - curVal) < 1e-5) pill.classList.add('active');
              pill.textContent = pr.label;
              pill.addEventListener('click', () => applyNumericVal(pr.val));
              presetsWrap.appendChild(pill);
            });
            row.appendChild(presetsWrap);
          }
        }

        paramBox.appendChild(row);
      });

      // Contextual helper tips for specific operators
      if (opItem.op === 'u') {
        const tipRow = document.createElement('div');
        tipRow.className = 'wb-tip-row';
        if (!topoInfo.allTriangles) {
          tipRow.innerHTML = `<span>Note: <code>u</code> subdivides triangular meshes. This mesh has non-triangular faces (${topoInfo.faceSizes.map(s => s + '-gons').join(', ')}).</span>`;
          const addZBtn = document.createElement('button');
          addZBtn.type = 'button';
          addZBtn.className = 'wb-pill';
          addZBtn.textContent = '+ Insert Z (Triangulate) before u';
          addZBtn.addEventListener('click', function () {
            currentChain.ops.splice(idx + 1, 0, { op: 'Z', args: [] });
            commitChain({ rebuildWorkbench: true });
          });
          tipRow.appendChild(addZBtn);
        } else {
          const prevOp = idx > 0 ? currentChain.ops[idx - 1].op : null;
          tipRow.innerHTML = `<span>Tip: Dualizing a subdivided triangle mesh yields a hexagonal Goldberg fullerene.</span>`;
          if (prevOp !== 'd') {
            const makeGoldbergBtn = document.createElement('button');
            makeGoldbergBtn.type = 'button';
            makeGoldbergBtn.className = 'wb-pill';
            makeGoldbergBtn.textContent = '+ Prepend Cd (Make Goldberg Polyhedron)';
            makeGoldbergBtn.addEventListener('click', function () {
              currentChain.ops.splice(idx, 0, { op: 'C', args: [] }, { op: 'd', args: [] });
              wbState.selectedOpIndex = idx + 2;
              commitChain({ rebuildWorkbench: true });
            });
            tipRow.appendChild(makeGoldbergBtn);
          }
        }
        paramBox.appendChild(tipRow);
      }

      container.appendChild(paramBox);
    }

    // Show Operator Switcher Grid if operator has no parameters OR user clicked "Swap Op ▾"
    if (!hasParams || wbState.showSwapPicker) {
      renderOpPickerGrid(container, {
        isSwap: true,
        currentOpCode: opItem.op,
        onSelectOp: (newOpDef) => {
          const defaultArgs = newOpDef.defaultArgs ? [...newOpDef.defaultArgs] : [];
          currentChain.ops[idx] = { op: newOpDef.op, args: defaultArgs };
          wbState.showSwapPicker = !(newOpDef.params && newOpDef.params.length > 0);
          commitChain({ rebuildWorkbench: true });
        }
      });
    }
  };

  // --- C. Add Operator Workbench ---
  const renderOpPickerWorkbench = function (container, { isSwap = false }) {
    const header = document.createElement('div');
    header.className = 'wb-header';
    const posDesc = wbState.insertAtIndex === 0
      ? 'Prepends to the front (outermost step) of the recipe'
      : `Inserts at step #${wbState.insertAtIndex + 1} in the recipe chain`;

    header.innerHTML = `
      <div class="wb-title">
        <strong>Add Polyhedron Operator</strong>
        <span class="wb-subtitle">&mdash; ${posDesc}</span>
      </div>
    `;
    const closeBtn = document.createElement('button');
    closeBtn.type = 'button';
    closeBtn.className = 'wb-close-btn';
    closeBtn.title = 'Close panel';
    closeBtn.innerHTML = '&times;';
    closeBtn.addEventListener('click', function () {
      wbState.mode = null;
      renderChainRow();
      renderWorkbench();
    });
    header.appendChild(closeBtn);
    container.appendChild(header);

    renderOpPickerGrid(container, {
      isSwap,
      currentOpCode: null,
      onSelectOp: (opDef) => {
        const defaultArgs = opDef.defaultArgs ? [...opDef.defaultArgs] : [];
        const insertIdx = Math.max(0, Math.min(currentChain.ops.length, wbState.insertAtIndex));
        currentChain.ops.splice(insertIdx, 0, { op: opDef.op, args: defaultArgs });

        // If the added operator accepts parameters, immediately focus its parameter sliders!
        if (opDef.params && opDef.params.length > 0) {
          wbState.mode = 'edit-op';
          wbState.selectedOpIndex = insertIdx;
          wbState.showSwapPicker = false;
        }
        commitChain({ rebuildWorkbench: true });
      }
    });
  };

  // Shared Operator Category Tabs + Pictographic Grid + Hover Status Bar
  const renderOpPickerGrid = function (container, { isSwap, currentOpCode, onSelectOp }) {
    const pickerWrap = document.createElement('div');
    pickerWrap.className = 'wb-op-picker';

    // Category filter tabs
    const tabsBar = document.createElement('div');
    tabsBar.className = 'wb-tabs-bar';

    const labelSpan = document.createElement('span');
    labelSpan.className = 'wb-tabs-label';
    labelSpan.textContent = isSwap ? 'Replace with:' : 'Category:';
    tabsBar.appendChild(labelSpan);

    OP_CATEGORIES.forEach(cat => {
      const tab = document.createElement('button');
      tab.type = 'button';
      tab.className = 'wb-tab-btn';
      if (wbState.activeCategory === cat.id) tab.classList.add('active');
      tab.textContent = cat.label;
      tab.addEventListener('click', function () {
        wbState.activeCategory = cat.id;
        renderWorkbench();
      });
      tabsBar.appendChild(tab);
    });
    pickerWrap.appendChild(tabsBar);

    // Operator cards grid
    const grid = document.createElement('div');
    grid.className = 'wb-op-grid';

    // Hover description bar at bottom of picker
    const hoverBar = document.createElement('div');
    hoverBar.className = 'wb-hover-bar';
    const defaultHoverText = isSwap
      ? 'Click any operator above to swap this step in-place • Hover for details'
      : 'Click any operator to add it to the recipe chain • ★ indicates live adjustable parameters';
    hoverBar.textContent = defaultHoverText;

    const filteredOps = wbState.activeCategory === 'all'
      ? OP_CATALOG
      : OP_CATALOG.filter(o => o.category === wbState.activeCategory);

    filteredOps.forEach(opDef => {
      const hasParams = Array.isArray(opDef.params) && opDef.params.length > 0;
      const card = document.createElement('button');
      card.type = 'button';
      card.className = 'wb-card wb-op-card';
      if (currentOpCode === opDef.op) card.classList.add('active');

      card.innerHTML = `
        <span class="wb-card-icon">${opDef.svg}</span>
        <span class="wb-card-info">
          <span class="wb-card-top">
            <span class="wb-card-code">${opDef.op}</span>
            ${hasParams ? `<span class="wb-card-param-star" title="Adjustable parameters">&#9881;&#xFE0E;</span>` : ''}
          </span>
          <span class="wb-card-name">${opDef.name}</span>
        </span>
      `;

      const updateHover = () => {
        hoverBar.innerHTML = `<strong><code>${opDef.op}</code> ${opDef.name}</strong>${opDef.equiv ? ` <em>(=${opDef.equiv})</em>` : ''}: ${opDef.desc}`;
      };

      card.addEventListener('mouseenter', updateHover);
      card.addEventListener('focus', updateHover);
      card.addEventListener('mouseleave', () => {
        hoverBar.textContent = defaultHoverText;
      });
      card.addEventListener('click', () => onSelectOp(opDef));

      grid.appendChild(card);
    });

    pickerWrap.appendChild(grid);
    pickerWrap.appendChild(hoverBar);
    container.appendChild(pickerWrap);
  };

  // Initial render
  renderChainRow();
  renderWorkbench();
  if (codeBadgeEl) {
    codeBadgeEl.textContent = serializeChainToRecipe(currentChain).split(/\s+/g)[0];
  }

  return {
    syncFromSpec,
    setTextMode
  };
};
