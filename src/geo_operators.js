// Polyhédronisme
// ================================================================================================
//
// A toy for constructing and manipulating polyhedra and other meshes
//
// Includes implementation of the conway polyhedral operators derived
// from code by mathematician and mathematical sculptor
// George W. Hart http://www.georgehart.com/
//
// Copyright 2026, Anselm Levskaya
// Released under the MIT License

/* eslint-disable camelcase */
/* eslint-disable standard/array-bracket-even-spacing */
/* eslint-disable no-multi-spaces */

import { add, sub, mult, dot, cross, mag, mag2, unit, normal, orthogonal, edgeDist, midpoint,
  oneThird, tween, copyVecArray, tangentPoint, calcCentroid, reciprocal, faceSignature,
  sqrt, mat3 } from './geo.js';
import { dual } from './topo_operators.js';
import { Polyhedron, COLOR_SENSITIVITY } from './polyhedron.js';

// ================================================================================================
// Fast 3x3 Matrix Inversion & Linear Algebra (Delegated to mat3)
// ================================================================================================

export const invert3x3 = mat3.invert;
export const matVecMul = mat3.multiplyVec3;

// ================================================================================================
// Canonicalization Algorithms
// ================================================================================================

// adjusts vertices on edges such that each edge is tangent to an origin sphere
export const tangentify = function (vertices, edges) {
  // hack to improve convergence
  const STABILITY_FACTOR = 0.1;
  // copy vertices
  const newVs = copyVecArray(vertices);
  for (let e of edges) {
    // the point closest to origin
    const t = tangentPoint(newVs[e[0]], newVs[e[1]]);
    // adjustment from sphere
    const c = mult(((STABILITY_FACTOR * 1) / 2) * (1 - sqrt(dot(t, t))), t);
    newVs[e[0]] = add(newVs[e[0]], c);
    newVs[e[1]] = add(newVs[e[1]], c);
  }
  return newVs;
};

// recenters entire polyhedron such that center of mass is at origin
export const recenter = function (vertices, edges) {
  // centers of edges
  const edgecenters = edges.map(([a, b]) => tangentPoint(vertices[a], vertices[b]));
  let polycenter = [0, 0, 0];
  // sum centers to find center of gravity
  for (let v of edgecenters) {
    polycenter = add(polycenter, v);
  }
  polycenter = mult(1 / edges.length, polycenter);
  // subtract off any deviation from center
  return vertices.map(x => sub(x, polycenter));
};

// rescales maximum radius of polyhedron to 1
export const rescale = function (vertices) {
  let maxExtent = 0;
  for (let i = 0; i < vertices.length; i++) {
    const m = mag(vertices[i]);
    if (m > maxExtent) maxExtent = m;
  }
  const s = maxExtent > 1e-12 ? 1 / maxExtent : 1;
  return vertices.map(x => [s * x[0], s * x[1], s * x[2]]);
};

// adjusts vertices in each face to improve its planarity
export const planarize = function (vertices, faces) {
  let v;
  const STABILITY_FACTOR = 0.1; // Hack to improve convergence
  const newVs = copyVecArray(vertices); // copy vertices
  for (var f of faces) {
    const coords = f.map(v => vertices[v]);
    let n = normal(coords); // find avg of normals for each vertex triplet
    const c = calcCentroid(coords); // find planar centroid
    if (dot(n, c) < 0) { // correct sign if needed
      n = mult(-1.0, n);
    }
    for (v of f) {  // project (vertex - centroid) onto normal, subtract off this component
      newVs[v] =
      sub(newVs[v],
        mult(dot(mult(STABILITY_FACTOR, n), sub(vertices[v], c)), n));
    }
  }
  return newVs;
};

// Clamped segment closest point to origin (keeps tangency point strictly inside edge segment [v1, v2])
export const segmentTangentPoint = function (v1, v2) {
  const d = sub(v2, v1);
  const m2 = mag2(d);
  if (m2 < 1e-14) return midpoint(v1, v2);
  let t = -dot(v1, d) / m2;
  if (t < 0.01) t = 0.01;
  else if (t > 0.99) t = 0.99;
  return add(v1, mult(t, d));
};

// Degree-Weighted Primal-Dual Spherical Tutte Untangler
// ------------------------------------------------------------------------------------------------
// Untangles 3-connected planar polyhedral graphs (including non-convex, lofted, extruded, or
// high-degree star-subdivided meshes) by alternating spherical face-center averaging and
// degree-weighted vertex relaxation on S^2 with center-of-mass deflation.
// Weighting vertices inversely by degree prevents high-degree hubs from crushing radiating small polygons.
export const sphericalTutteUntangle = function (poly, nSteps = 80) {
  const nV = poly.vertices.length;
  const faces = poly.faces;
  const nF = faces.length;

  const vertexFaces = Array.from({ length: nV }, () => []);
  const neighbors = Array.from({ length: nV }, () => new Set());
  for (let fIdx = 0; fIdx < nF; fIdx++) {
    const f = faces[fIdx];
    for (let i = 0; i < f.length; i++) {
      const v1 = f[i];
      const v2 = f[(i + 1) % f.length];
      vertexFaces[v1].push(fIdx);
      neighbors[v1].add(v2);
      neighbors[v2].add(v1);
    }
  }
  const adj = neighbors.map(set => Array.from(set));
  const deg = adj.map(a => a.length || 1);

  let V = poly.vertices.map(v => unit(v));

  for (let step = 0; step < nSteps; step++) {
    // 1. Spherical face centroids weighted inversely by vertex degree
    const F = new Array(nF);
    for (let fIdx = 0; fIdx < nF; fIdx++) {
      const f = faces[fIdx];
      let fc0 = 0;
      let fc1 = 0;
      let fc2 = 0;
      for (let vIdx of f) {
        const w = 1.0 / deg[vIdx];
        const v = V[vIdx];
        fc0 += w * v[0];
        fc1 += w * v[1];
        fc2 += w * v[2];
      }
      F[fIdx] = unit([fc0, fc1, fc2]);
    }

    // 2. Update vertices from incident face centroids (weighted by 1/|f|) and neighbors (weighted by 1/deg(j))
    const newV = new Array(nV);
    for (let i = 0; i < nV; i++) {
      let cx = 0;
      let cy = 0;
      let cz = 0;
      const incF = vertexFaces[i];
      const nbs = adj[i];
      for (let fIdx of incF) {
        const w = 1.0 / faces[fIdx].length;
        const fc = F[fIdx];
        cx += w * fc[0];
        cy += w * fc[1];
        cz += w * fc[2];
      }
      for (let j of nbs) {
        const w = 1.0 / deg[j];
        const vj = V[j];
        cx += w * vj[0];
        cy += w * vj[1];
        cz += w * vj[2];
      }
      newV[i] = unit([cx, cy, cz]);
    }
    V = newV;

    // 3. Hyperbolic center-of-mass deflation on S^2
    let com = [0, 0, 0];
    for (let v of V) com = add(com, v);
    com = mult(1.0 / nV, com);
    if (mag(com) > 1e-5) {
      V = V.map(v => unit(sub(v, mult(0.5, com))));
    }
  }

  return V;
};

// Unified Tripartite Primal-Dual-Edge Levenberg-Marquardt Canonicalizer
// ------------------------------------------------------------------------------------------------
// Realizes the unique convex canonical polyhedron (all faces planar and all edges tangent to the
// unit midsphere S^2) for any 3-connected planar graph.
//
// Mathematical formulation (Tripartite Incidence Identity):
// At the canonical realization with primal vertices v_i, dual face vectors w_f (plane w_f . x = 1),
// and unit midsphere edge tangency points u_e in S^2 (||u_e|| = 1), all three geometric conditions
// share the exact same bilinear incidence form:
//   1. Face Planarity:        w_f . v_i = 1   for all incident (i, f)
//   2. Primal Edge Tangency:  u_e . v_i = 1   for all incident (i, e)  (since u_e _|_ (v_j - v_i))
//   3. Dual Edge Tangency:    u_e . w_f = 1   for all incident (f, e)  (since u_e _|_ (w_f2 - w_f1))
// Solving these coupled 3x3 normal equations jointly eliminates operator-splitting drift and
// converges to machine precision even on extreme multi-scale / high-degree topologies.
export const canonicalize = function (poly, Niter, keepflat) {
  if (Niter === undefined || Niter <= 1) { Niter = 150; }
  if (keepflat === undefined) { keepflat = 0; }

  console.log(`Canonicalizing ${poly.name} (Unified Tripartite Primal-Dual-Edge LM)...`);
  const faces = poly.faces;
  const nV = poly.vertices.length;
  const nF = faces.length;

  // 1. Build Vertex-Face, Vertex-Edge, and Face-Edge incidence tables
  const vertexFaces = Array.from({ length: nV }, () => []);
  const vertexEdges = Array.from({ length: nV }, () => []);
  const faceEdges = Array.from({ length: nF }, () => []);

  const edgeMap = new Map();
  faces.forEach((f, fIdx) => {
    f.forEach(vIdx => vertexFaces[vIdx].push(fIdx));
    for (let i = 0; i < f.length; i++) {
      const v1 = f[i];
      const v2 = f[(i + 1) % f.length];
      const key = v1 < v2 ? `${v1}~${v2}` : `${v2}~${v1}`;
      if (!edgeMap.has(key)) {
        edgeMap.set(key, { v1, v2, f1: fIdx, f2: -1 });
      } else {
        edgeMap.get(key).f2 = fIdx;
      }
    }
  });
  const edges = Array.from(edgeMap.values());
  const nE = edges.length;
  edges.forEach((e, eIdx) => {
    vertexEdges[e.v1].push(eIdx);
    vertexEdges[e.v2].push(eIdx);
    if (e.f1 >= 0) faceEdges[e.f1].push(eIdx);
    if (e.f2 >= 0) faceEdges[e.f2].push(eIdx);
  });

  // 2. Detect if topology needs Spherical Tutte untangling (coplanar subfaces, reflex clefts, or missed segments)
  const initNormals = faces.map(f => normal(f.map(v => poly.vertices[v])));
  let needsUntangling = false;
  for (let e of edges) {
    if (e.f1 >= 0 && e.f2 >= 0) {
      const cosAngle = dot(initNormals[e.f1], initNormals[e.f2]);
      const c1 = calcCentroid(faces[e.f1].map(v => poly.vertices[v]));
      if (cosAngle > 0.999 || dot(initNormals[e.f2], sub(c1, poly.vertices[e.v1])) > 0.01) {
        needsUntangling = true;
        break;
      }
    }
  }

  let vertices = needsUntangling ? sphericalTutteUntangle(poly, 80) : copyVecArray(poly.vertices);

  // 3. Initial rescaling to unit average edge tangency distance
  let initialSumD = 0;
  for (let e of edges) {
    initialSumD += mag(segmentTangentPoint(vertices[e.v1], vertices[e.v2]));
  }
  if (initialSumD > 1e-6) {
    const initScale = nE / initialSumD;
    vertices = vertices.map(v => mult(initScale, v));
  }

  // 4. Initialize dual face vectors w_f (normal / distance) and unit edge tangency points u_e
  let dualW = faces.map(face => {
    const coords = face.map(v => vertices[v]);
    let n = normal(coords);
    const c = calcCentroid(coords);
    let dist = dot(n, c);
    if (dist < 0.1) dist = 1.0;
    return mult(1.0 / dist, n);
  });

  let edgeU = edges.map(e => unit(segmentTangentPoint(vertices[e.v1], vertices[e.v2])));

  // Levenberg-Marquardt damping parameter and tangency coupling weight
  let lambda = 0.15;
  const wTangency = keepflat === 0 ? 0.5 : 0.0;
  let maxChange = 1.0;

  // Pre-allocated flat buffers for 3x3 normal equations
  const M = mat3.create();
  const b = [0, 0, 0];
  const invM = mat3.create();

  for (let iter = 0; iter < Niter; iter++) {
    const oldVs = copyVecArray(vertices);

    if (keepflat === 0) {
      // --- Step A: Update shared unit midsphere tangency points u_e from primal & dual segments ---
      for (let eIdx = 0; eIdx < nE; eIdx++) {
        const e = edges[eIdx];
        const tpV = unit(segmentTangentPoint(vertices[e.v1], vertices[e.v2]));
        if (e.f1 >= 0 && e.f2 >= 0) {
          const tpW = unit(segmentTangentPoint(dualW[e.f1], dualW[e.f2]));
          edgeU[eIdx] = unit(add(tpV, tpW));
        } else {
          edgeU[eIdx] = tpV;
        }
      }

      // --- Step B: Center midsphere tangency points (sum u_e = 0) ---
      let centerU = [0, 0, 0];
      for (let eIdx = 0; eIdx < nE; eIdx++) {
        centerU = add(centerU, edgeU[eIdx]);
      }
      centerU = mult(1.0 / nE, centerU);
      if (mag(centerU) > 1e-7) {
        for (let eIdx = 0; eIdx < nE; eIdx++) {
          edgeU[eIdx] = unit(sub(edgeU[eIdx], centerU));
        }
        for (let i = 0; i < nV; i++) {
          vertices[i] = sub(vertices[i], centerU);
        }
      }
    }

    // --- Step C: Unified Dual Solve for w_f (from v_i . w_f = 1 and u_e . w_f = 1) ---
    for (let fIdx = 0; fIdx < nF; fIdx++) {
      const fVerts = faces[fIdx];
      const fEdges = faceEdges[fIdx];
      M[0] = 0; M[1] = 0; M[2] = 0;
      M[3] = 0; M[4] = 0; M[5] = 0;
      M[6] = 0; M[7] = 0; M[8] = 0;
      b[0] = 0; b[1] = 0; b[2] = 0;

      for (let vIdx of fVerts) {
        const v = vertices[vIdx];
        const v0 = v[0]; const v1 = v[1]; const v2 = v[2];
        b[0] += v0; b[1] += v1; b[2] += v2;

        M[0] += v0 * v0; M[1] += v0 * v1; M[2] += v0 * v2;
        M[3] += v1 * v0; M[4] += v1 * v1; M[5] += v1 * v2;
        M[6] += v2 * v0; M[7] += v2 * v1; M[8] += v2 * v2;
      }

      if (wTangency > 0) {
        for (let eIdx of fEdges) {
          const u = edgeU[eIdx];
          const u0 = u[0]; const u1 = u[1]; const u2 = u[2];
          b[0] += wTangency * u0; b[1] += wTangency * u1; b[2] += wTangency * u2;

          M[0] += wTangency * u0 * u0; M[1] += wTangency * u0 * u1; M[2] += wTangency * u0 * u2;
          M[3] += wTangency * u1 * u0; M[4] += wTangency * u1 * u1; M[5] += wTangency * u1 * u2;
          M[6] += wTangency * u2 * u0; M[7] += wTangency * u2 * u1; M[8] += wTangency * u2 * u2;
        }
      }

      const wOld = dualW[fIdx];
      M[0] += lambda; M[4] += lambda; M[8] += lambda;
      b[0] += lambda * wOld[0];
      b[1] += lambda * wOld[1];
      b[2] += lambda * wOld[2];

      if (mat3.invert(M, invM)) {
        const newW = mat3.multiplyVec3(invM, b);
        const rW = mag(newW);
        if (rW > 50.0) {
          dualW[fIdx] = mult(50.0 / rW, newW);
        } else if (rW < 0.05) {
          dualW[fIdx] = mult(0.05 / rW, newW);
        } else {
          dualW[fIdx] = newW;
        }
      }
    }

    // --- Step D: Unified Primal Solve for v_i (from w_f . v_i = 1 and u_e . v_i = 1) ---
    for (let i = 0; i < nV; i++) {
      const incFaces = vertexFaces[i];
      const incEdges = vertexEdges[i];
      if (incFaces.length < 3) continue;

      M[0] = 0; M[1] = 0; M[2] = 0;
      M[3] = 0; M[4] = 0; M[5] = 0;
      M[6] = 0; M[7] = 0; M[8] = 0;
      b[0] = 0; b[1] = 0; b[2] = 0;

      for (let fIdx of incFaces) {
        const w = dualW[fIdx];
        const w0 = w[0]; const w1 = w[1]; const w2 = w[2];
        b[0] += w0; b[1] += w1; b[2] += w2;

        M[0] += w0 * w0; M[1] += w0 * w1; M[2] += w0 * w2;
        M[3] += w1 * w0; M[4] += w1 * w1; M[5] += w1 * w2;
        M[6] += w2 * w0; M[7] += w2 * w1; M[8] += w2 * w2;
      }

      if (wTangency > 0) {
        for (let eIdx of incEdges) {
          const u = edgeU[eIdx];
          const u0 = u[0]; const u1 = u[1]; const u2 = u[2];
          b[0] += wTangency * u0; b[1] += wTangency * u1; b[2] += wTangency * u2;

          M[0] += wTangency * u0 * u0; M[1] += wTangency * u0 * u1; M[2] += wTangency * u0 * u2;
          M[3] += wTangency * u1 * u0; M[4] += wTangency * u1 * u1; M[5] += wTangency * u1 * u2;
          M[6] += wTangency * u2 * u0; M[7] += wTangency * u2 * u1; M[8] += wTangency * u2 * u2;
        }
      }

      const vOld = vertices[i];
      M[0] += lambda; M[4] += lambda; M[8] += lambda;
      b[0] += lambda * vOld[0];
      b[1] += lambda * vOld[1];
      b[2] += lambda * vOld[2];

      if (mat3.invert(M, invM)) {
        const newV = mat3.multiplyVec3(invM, b);
        const rNew = mag(newV);
        if (rNew > 50.0) {
          vertices[i] = mult(50.0 / rNew, newV);
        } else if (rNew < 0.05) {
          vertices[i] = mult(0.05 / rNew, newV);
        } else {
          vertices[i] = newV;
        }
      }
    }

    // Adaptive damping decay
    if (iter > 5) {
      lambda = Math.max(1e-4, lambda * 0.93);
    }

    // Check convergence
    maxChange = 0;
    for (let i = 0; i < nV; i++) {
      const d = mag(sub(vertices[i], oldVs[i]));
      if (d > maxChange) maxChange = d;
    }
    if (maxChange < 1e-8) {
      break;
    }
  }

  vertices = rescale(vertices);
  console.log(`[canonicalization done, last |deltaV|=${maxChange}]`);
  return new Polyhedron(vertices, poly.faces, poly.name);
};

// Fast Undamped Primal-Dual Solver (cheap option for simple polyhedra)
export const canonicalizeFast = function (poly, Niter = 50, keepflat = 0) {
  return canonicalize(poly, Niter, keepflat);
};

// Hacky Canonicalization Algorithm
// --------------------------------------------------------------------
// Using center of gravity of vertices for each face to planarize faces

// get the spherical reciprocals of face centers
export const reciprocalC = function (poly) {
  const centers = poly.centers();
  for (let c of centers) {
    c = mult(1.0 / dot(c, c), c);
  }
  return centers;
};

// make array of vertices reciprocal to given planes
export const reciprocalN = function (poly) {
  const ans = [];
  for (let f of poly.faces) { // for each face
    let centroid    = [0, 0, 0]; // running sum of vertex coords
    let normalV     = [0, 0, 0]; // running sum of normal vectors
    let avgEdgeDist =    0.0;  // running sum for avg edge distance

    let [v1, v2] = f.slice(-2);
    for (let v3 of f) {
      centroid     = add(centroid, poly.vertices[v3]);
      normalV      = add(normalV, orthogonal(poly.vertices[v1], poly.vertices[v2], poly.vertices[v3]));
      avgEdgeDist += edgeDist(poly.vertices[v1], poly.vertices[v2]);
      [v1, v2] = [v2, v3];
    } // shift over one

    centroid    = mult(1.0 / f.length, centroid);
    normalV     = unit(normalV);
    avgEdgeDist = avgEdgeDist / f.length;
    const tmp   = reciprocal(mult(dot(centroid, normalV), normalV)); // based on face
    ans.push(mult((1 + avgEdgeDist) / 2, tmp));
  } // edge correction

  return ans;
};

export const canonicalXYZ = function (poly, nIterations) {
  if (!nIterations) { nIterations = 1; }
  const dpoly = dual(poly);
  console.log(`Pseudo-canonicalizing ${poly.name}...`);

  // iteratively reciprocate face normals
  for (let count = 0, end = nIterations; count < end; count++) {
    dpoly.vertices = reciprocalN(poly);
    poly.vertices  = reciprocalN(dpoly);
  }

  return new Polyhedron(poly.vertices, poly.faces, poly.name);
};

// quick planarization
export const adjustXYZ = function (poly, nIterations) {
  if (!nIterations) { nIterations = 1; }
  const dpoly = dual(poly); // v's of dual are in order of arg's f's
  console.log(`Planarizing ${poly.name}...`);

  for (let count = 0, end = nIterations; count < end; count++) {
    // reciprocate face centers
    dpoly.vertices = reciprocalC(poly);
    poly.vertices  = reciprocalC(dpoly);
  }

  return new Polyhedron(poly.vertices, poly.faces, poly.name);
};

// ================================================================================================
// Symmetrize Operator ('S')
// ================================================================================================
//
// Refines polyhedron geometry to carry the original base-polyhedron's symmetry (both global
// 3D point-group isometries and local cellular regularity on non-spherical / Johnson solids)
// while converging the congruence face classes produced by Conway and "gonzo" operators:
//   1. Extracts the exact 3D point-group symmetry G <= O(3) of the base seed via flag-BFS +
//      Kabsch polar decomposition, and projects onto the symmetric subspace via Reynolds averaging.
//   2. Reconstructs an intrinsic cellular scaffold along the operator chain, removing the
//      extrinsic spherical `unit(...)` warp in gyro/propellor/whirl and propagating true
//      vertex/face anchors across dual/ambo/kis so ortho/meta/join/truncate/bevel/snub
//      preserve base face/edge/vertex proportions on non-spherical solids.
//   3. Runs provenance-guided O(2) Procrustes + Planarity ("Shape-Up") local-global iterations
//      that align sibling sub-faces within each cellular role class to a common planar archetype.

export const extractSymmetryGroup = function (poly, tol = 0.22) {
  const faces = poly.faces;
  const nF = faces.length;
  const nV = poly.vertices.length;
  if (nF === 0 || nV === 0) return [];

  const vc = calcCentroid(poly.vertices);
  const V = poly.vertices.map(v => sub(v, vc));

  const heMap = new Map();
  for (let f = 0; f < nF; f++) {
    const fv = faces[f];
    const k = fv.length;
    for (let i = 0; i < k; i++) {
      heMap.set(`${fv[i]}_${fv[(i + 1) % k]}`, { f, i });
    }
  }

  const k0 = faces[0].length;
  const vPerms = [];
  for (let fT = 0; fT < nF; fT++) {
    if (faces[fT].length !== k0) continue;
    for (let iT = 0; iT < k0; iT++) {
      for (const dir of [1, -1]) {
        const vMap = new Int32Array(nV).fill(-1);
        const fVis = new Uint8Array(nF);
        const queue = [[0, 0, fT, iT]];
        fVis[0] = 1;
        let ok = true;
        while (queue.length > 0 && ok) {
          const [fA, iA, fB, iB] = queue.pop();
          const fvA = faces[fA];
          const fvB = faces[fB];
          const k = fvA.length;
          if (fvB.length !== k) { ok = false; break; }
          for (let s = 0; s < k; s++) {
            const uA = fvA[(iA + s) % k];
            const uB = fvB[(iB + (dir * s) + (k * 10)) % k];
            if (vMap[uA] !== -1 && vMap[uA] !== uB) { ok = false; break; }
            vMap[uA] = uB;
          }
          if (!ok) break;
          for (let s = 0; s < k; s++) {
            const uA1 = fvA[(iA + s) % k];
            const uA2 = fvA[(iA + s + 1) % k];
            const oppA = heMap.get(`${uA2}_${uA1}`);
            if (!oppA || fVis[oppA.f]) continue;
            const uB1 = vMap[uA1];
            const uB2 = vMap[uA2];
            const oppB = heMap.get(dir === 1 ? `${uB2}_${uB1}` : `${uB1}_${uB2}`);
            if (!oppB) { ok = false; break; }
            fVis[oppA.f] = 1;
            queue.push([oppA.f, oppA.i, oppB.f, dir === 1 ? oppB.i : (oppB.i + 1) % faces[oppB.f].length]);
          }
        }
        if (ok) vPerms.push(vMap);
      }
    }
  }

  let scale2 = 0;
  for (const v of V) scale2 += mag2(v);

  const ops = [];
  for (const vMap of vPerms) {
    const M = [0, 0, 0, 0, 0, 0, 0, 0, 0];
    for (let i = 0; i < nV; i++) {
      const a = V[vMap[i]];
      const b = V[i];
      M[0] += a[0] * b[0]; M[1] += a[0] * b[1]; M[2] += a[0] * b[2];
      M[3] += a[1] * b[0]; M[4] += a[1] * b[1]; M[5] += a[1] * b[2];
      M[6] += a[2] * b[0]; M[7] += a[2] * b[1]; M[8] += a[2] * b[2];
    }
    let Q = Array.from(M);
    const invQ = mat3.create();
    let ok = true;
    for (let it = 0; it < 15; it++) {
      if (!mat3.invert(Q, invQ)) { ok = false; break; }
      for (let r = 0; r < 3; r++) {
        for (let c = 0; c < 3; c++) {
          Q[(r * 3) + c] = 0.5 * (Q[(r * 3) + c] + invQ[(c * 3) + r]);
        }
      }
    }
    if (!ok) continue;
    let err2 = 0;
    for (let i = 0; i < nV; i++) {
      err2 += mag2(sub(mat3.multiplyVec3(Q, V[i]), V[vMap[i]]));
    }
    if (Math.sqrt(err2 / (scale2 || 1)) < tol) {
      const QT = [Q[0], Q[3], Q[6], Q[1], Q[4], Q[7], Q[2], Q[5], Q[8]];
      ops.push({ vMap, QT });
    }
  }
  return ops;
};

export const applyReynolds = function (V, groupOps) {
  if (!groupOps || groupOps.length <= 1) return copyVecArray(V);
  const nV = V.length;
  const G = groupOps.length;
  const vc = calcCentroid(V);
  const Vc = V.map(v => sub(v, vc));
  const out = Array.from({ length: nV }, () => [0, 0, 0]);
  for (const { vMap, QT } of groupOps) {
    for (let i = 0; i < nV; i++) {
      const mv = mat3.multiplyVec3(QT, Vc[vMap[i]]);
      out[i][0] += mv[0] / G;
      out[i][1] += mv[1] / G;
      out[i][2] += mv[2] / G;
    }
  }
  return out;
};

// Intrinsic step-by-step cellular scaffold reconstruction
const reconstructStep = function (parent, child, opName, opArgs = []) {
  if (!parent.vertAnchors) parent.vertAnchors = parent.vertices.map(v => v.slice());
  if (!parent.faceAnchors) parent.faceAnchors = parent.centers();
  const pRoles = parent.faceRoles || parent.faces.map(f => `${f.length}`);

  const vRoles = Array.from({ length: parent.vertices.length }, () => []);
  const eRoles = new Map();
  for (let i = 0; i < parent.faces.length; i++) {
    const f = parent.faces[i];
    const r = pRoles[i];
    for (let k = 0; k < f.length; k++) {
      const u = f[k];
      const v = f[(k + 1) % f.length];
      vRoles[u].push(r);
      const ek = u < v ? `${u}_${v}` : `${v}_${u}`;
      if (!eRoles.has(ek)) eRoles.set(ek, []);
      eRoles.get(ek).push(r);
    }
  }
  const vertRoleStr = vRoles.map(arr => arr.slice().sort().join(','));
  const edgeRoleStr = (u, v) => {
    const ek = u < v ? `${u}_${v}` : `${v}_${u}`;
    return (eRoles.get(ek) || []).slice().sort().join(',');
  };

  const pVerts = parent.vertAnchors;
  const pFaces = parent.faceAnchors;
  const pNormals = parent.faces.map(f => normal(f.map(vi => pVerts[vi])));
  const eLen = parent.minEdgeLength() || 1.0;

  if (opName === 'd') {
    child.vertices = pFaces.map(v => v.slice());
    child.vertAnchors = pFaces.map(v => v.slice());
    child.faceAnchors = pVerts.map(v => v.slice());
    child.faceRoles = vertRoleStr.map(r => `dualV(${r})`);
    return;
  }

  if (opName === 'r') {
    child.vertices = pVerts.map(v => mult(-1, v));
    child.vertAnchors = child.vertices.map(v => v.slice());
    child.faceAnchors = pFaces.map(f => mult(-1, f));
    child.faceRoles = pRoles.slice();
    return;
  }

  if (!child.vertNames || !child.faceNames) {
    child.vertAnchors = child.vertices.map(v => v.slice());
    child.faceAnchors = child.centers();
    child.faceRoles = child.faces.map(f => `${f.length}`);
    return;
  }

  const newV = child.vertices.map(v => v.slice());
  const vAnchors = child.vertices.map(v => v.slice());

  for (let idx = 0; idx < child.vertNames.length; idx++) {
    const vn = child.vertNames[idx];
    let m;
    if ((m = vn.match(/^v(\d+)$/))) {
      const vi = +m[1];
      newV[idx] = pVerts[vi].slice();
      vAnchors[idx] = pVerts[vi].slice();
    } else if ((m = vn.match(/^center(\d+)$/))) {
      const fi = +m[1];
      const lift = opName === 'g' ? 0.22 * eLen : 0.0;
      const pos = add(pFaces[fi], mult(lift, pNormals[fi]));
      newV[idx] = pos;
      vAnchors[idx] = pFaces[fi].slice();
    } else if ((m = vn.match(/^apex(\d+)$/))) {
      const fi = +m[1];
      const apexdist = opArgs.length >= 2 ? opArgs[1] : (parent._op === 'd' ? 0.0 : 0.1 * eLen);
      const pos = add(pFaces[fi], mult(apexdist, pNormals[fi]));
      newV[idx] = pos;
      vAnchors[idx] = pFaces[fi].slice();
    } else if ((m = vn.match(/^(\d+)~(\d+)$/))) {
      const v1 = +m[1];
      const v2 = +m[2];
      const pos = oneThird(pVerts[v1], pVerts[v2]);
      newV[idx] = pos;
      vAnchors[idx] = pos;
    } else if ((m = vn.match(/^center(\d+)~(\d+)$/))) {
      const fi = +m[1];
      const v1 = +m[2];
      const f = parent.faces[fi];
      const k = f.indexOf(v1);
      const v2 = f[(k + 1) % f.length];
      const v1_2 = oneThird(pVerts[v1], pVerts[v2]);
      const cOut = add(pFaces[fi], mult(0.18 * eLen, pNormals[fi]));
      const pos = oneThird(cOut, v1_2);
      newV[idx] = pos;
      vAnchors[idx] = pos;
    } else if ((m = vn.match(/^(\d+)_(\d+)$/))) {
      const a = +m[1];
      const b = +m[2];
      if (opName === 'c') {
        const pos = add(tween(pVerts[b], pFaces[a], 0.32), mult(0.18 * eLen, pNormals[a]));
        newV[idx] = pos;
        vAnchors[idx] = pos;
      } else {
        const mp = midpoint(pVerts[a], pVerts[b]);
        newV[idx] = mp;
        vAnchors[idx] = mp;
      }
    } else if ((m = vn.match(/^inner_(\d+)_(\d+)_(\d+)$/))) {
      const fi = +m[1];
      const v1 = +m[2];
      const v2 = +m[3];
      const mp = midpoint(pVerts[v1], pVerts[v2]);
      const pos = midpoint(mp, pFaces[fi]);
      newV[idx] = pos;
      vAnchors[idx] = pos;
    } else if ((m = vn.match(/^v(\d+)~v(\d+)$/))) {
      const v1 = +m[1];
      const v2 = +m[2];
      let fi = 0;
      for (let fIdx = 0; fIdx < parent.faces.length; fIdx++) {
        const f = parent.faces[fIdx];
        for (let k = 0; k < f.length; k++) {
          if (f[k] === v1 && f[(k + 1) % f.length] === v2) {
            fi = fIdx;
            break;
          }
        }
      }
      const pos = midpoint(midpoint(pVerts[v1], pVerts[v2]), pFaces[fi]);
      newV[idx] = pos;
      vAnchors[idx] = pos;
    } else if ((m = vn.match(/^f(\d+)v(\d+)$/)) && opName === 'n') {
      const fi = +m[1];
      const vi = +m[2];
      const inset_dist = opArgs.length >= 2 ? opArgs[1] : 0.5;
      const popout_dist = opArgs.length >= 3 ? opArgs[2] : -0.2;
      const pos = add(tween(pVerts[vi], pFaces[fi], inset_dist), mult(popout_dist, pNormals[fi]));
      newV[idx] = pos;
      vAnchors[idx] = pos;
    }
  }

  child.vertices = newV;
  child.vertAnchors = vAnchors;

  const cCenters = child.centers();
  child.faceAnchors = new Array(child.faces.length);
  child.faceRoles = new Array(child.faces.length);

  for (let fIdx = 0; fIdx < child.faces.length; fIdx++) {
    const fn = child.faceNames[fIdx] || '';
    let m;
    if ((m = fn.match(/^orig(\d+)$/))) {
      child.faceAnchors[fIdx] = pFaces[+m[1]].slice();
      child.faceRoles[fIdx] = `orig(${pRoles[+m[1]]})`;
    } else if ((m = fn.match(/^dual(\d+)$/))) {
      child.faceAnchors[fIdx] = pVerts[+m[1]].slice();
      child.faceRoles[fIdx] = `dual(${vertRoleStr[+m[1]]})`;
    } else if ((m = fn.match(/^(\d+)_v(\d+)$/))) {
      const fi = +m[1];
      const v1 = +m[2];
      const f = parent.faces[fi];
      const v2 = f[(f.indexOf(v1) + 1) % f.length];
      const p1 = pVerts[v1];
      const p2 = pVerts[v2];
      const p3 = pFaces[fi];
      child.faceAnchors[fIdx] = add(mult(0.5, p3), mult(0.25, add(p1, p2)));
      child.faceRoles[fIdx] = `kis(${pRoles[fi]}:${vertRoleStr[v1]}:${vertRoleStr[v2]})`;
    } else if ((m = fn.match(/^in(\d+)$/))) {
      child.faceAnchors[fIdx] = pFaces[+m[1]].slice();
      child.faceRoles[fIdx] = `in(${pRoles[+m[1]]})`;
    } else if ((m = fn.match(/^c(\d+)$/))) {
      child.faceAnchors[fIdx] = cCenters[fIdx];
      child.faceRoles[fIdx] = `c(${pRoles[+m[1]]})`;
    } else if ((m = fn.match(/^f_in_(\d+)$/))) {
      child.faceAnchors[fIdx] = pFaces[+m[1]].slice();
      child.faceRoles[fIdx] = `f_in(${pRoles[+m[1]]})`;
    } else if ((m = fn.match(/^(\d+)f(\d+)$/))) {
      child.faceAnchors[fIdx] = cCenters[fIdx];
      child.faceRoles[fIdx] = `blade(${pRoles[+m[1]]})`;
    } else if ((m = fn.match(/^f(\d+)_(\d+)_(\d+)$/))) {
      child.faceAnchors[fIdx] = cCenters[fIdx];
      child.faceRoles[fIdx] = `fedge(${pRoles[+m[1]]})`;
    } else if ((m = fn.match(/^f(\d+)_(\d+)$/))) {
      child.faceAnchors[fIdx] = cCenters[fIdx];
      child.faceRoles[fIdx] = `fcorner(${pRoles[+m[1]]})`;
    } else if ((m = fn.match(/^f(\d+)v(\d+)$/))) {
      child.faceAnchors[fIdx] = cCenters[fIdx];
      child.faceRoles[fIdx] = `pcorner(${pRoles[+m[1]]})`;
    } else if ((m = fn.match(/^fv(\d+)~v(\d+)$/))) {
      child.faceAnchors[fIdx] = cCenters[fIdx];
      child.faceRoles[fIdx] = `pedge(${edgeRoleStr(+m[1], +m[2])})`;
    } else if ((m = fn.match(/^hex(\d+)_(\d+)$/))) {
      child.faceAnchors[fIdx] = cCenters[fIdx];
      child.faceRoles[fIdx] = `hex(${edgeRoleStr(+m[1], +m[2])})`;
    } else if ((m = fn.match(/^fj(\d+)_(\d+)$/))) {
      child.faceAnchors[fIdx] = cCenters[fIdx];
      child.faceRoles[fIdx] = `fj(${edgeRoleStr(+m[1], +m[2])})`;
    } else if ((m = fn.match(/^ex(\d+)$/))) {
      child.faceAnchors[fIdx] = cCenters[fIdx];
      child.faceRoles[fIdx] = `ex(${pRoles[+m[1]]})`;
    } else if ((m = fn.match(/^(\d+)v(\d+)$/))) {
      child.faceAnchors[fIdx] = cCenters[fIdx];
      child.faceRoles[fIdx] = `collar(${pRoles[+m[1]]})`;
    } else {
      child.faceAnchors[fIdx] = cCenters[fIdx];
      child.faceRoles[fIdx] = `role_${child.faces[fIdx].length}`;
    }
  }
};

export const symmetrize = function (poly, Niter = 60) {
  if (Niter === undefined || Niter <= 1) { Niter = 60; }
  console.log(`Symmetrizing ${poly.name}...`);

  // 1. Unwind provenance chain to the base seed polyhedron
  const chain = [];
  let curr = poly;
  while (curr && curr._parent) {
    chain.push(curr);
    curr = curr._parent;
  }
  chain.reverse();

  // Clone vertices on chain nodes before reconstructing so inputs are not mutated
  const base = new Polyhedron(copyVecArray(curr.vertices), curr.faces, curr.name);
  const baseGroup = extractSymmetryGroup(base, 0.22);
  base.vertices = applyReynolds(base.vertices, baseGroup);
  base.vertAnchors = base.vertices.map(v => v.slice());
  base.faceAnchors = base.centers();
  base.faceRoles = base.faces.map(f => `${f.length}`);

  let parent = base;
  for (const origStep of chain) {
    const stepPoly = new Polyhedron(copyVecArray(origStep.vertices), origStep.faces, origStep.name);
    stepPoly._parent = parent;
    stepPoly._op = origStep._op;
    stepPoly._opArgs = origStep._opArgs;
    stepPoly.vertNames = origStep.vertNames;
    stepPoly.faceNames = origStep.faceNames;
    reconstructStep(parent, stepPoly, stepPoly._op, stepPoly._opArgs);
    parent = stepPoly;
  }

  const workPoly = parent;
  const finalGroup = extractSymmetryGroup(workPoly, 0.22);
  const edges = workPoly.edges();
  let V = applyReynolds(workPoly.vertices, finalGroup);
  V = recenter(V, edges);
  V = rescale(V);

  const faces = workPoly.faces;
  const nF = faces.length;
  const nV = V.length;

  const countClasses = (verts) => {
    const mem = new Set();
    for (let fIdx = 0; fIdx < nF; fIdx++) {
      mem.add(faceSignature(faces[fIdx].map(vi => verts[vi]), COLOR_SENSITIVITY));
    }
    return mem.size;
  };

  let bestV = copyVecArray(V);
  let bestClasses = countClasses(V);

  const roles = workPoly.faceRoles || faces.map(f => `r_${f.length}`);
  const roleGroups = new Map();
  for (let fi = 0; fi < nF; fi++) {
    const key = `${faces[fi].length}|${roles[fi]}`;
    if (!roleGroups.has(key)) roleGroups.set(key, []);
    roleGroups.get(key).push(fi);
  }

  const projectFace2D = (fi, verts) => {
    const f = faces[fi];
    const pts3 = f.map(v => verts[v]);
    const c = calcCentroid(pts3);
    let n = normal(pts3);
    if (mag2(n) < 1e-12) n = [0, 0, 1];
    let u = sub(pts3[0], c);
    u = sub(u, mult(dot(u, n), n));
    if (mag2(u) < 1e-12) u = [1, 0, 0];
    u = unit(u);
    const vAx = cross(n, u);
    const pts2 = pts3.map(pt => {
      const d = sub(pt, c);
      return [dot(d, u), dot(d, vAx)];
    });
    return { c, u, vAx, n, pts2 };
  };

  const fitO2At = (pts2, ref2, shift, dir) => {
    const k = pts2.length;
    let cLab = 0;
    let sLab = 0;
    for (let i = 0; i < k; i++) {
      const idx = (shift + (dir * i) + (k * 10)) % k;
      const px = pts2[idx][0];
      const py = dir * pts2[idx][1];
      const rx = ref2[i][0];
      const ry = ref2[i][1];
      cLab += (px * rx) + (py * ry);
      sLab += (px * ry) - (py * rx);
    }
    const norm = Math.hypot(cLab, sLab) || 1;
    const cosT = cLab / norm;
    const sinT = sLab / norm;
    let err = 0;
    for (let i = 0; i < k; i++) {
      const idx = (shift + (dir * i) + (k * 10)) % k;
      const px = pts2[idx][0];
      const py = dir * pts2[idx][1];
      const dx = ((px * cosT) - (py * sinT)) - ref2[i][0];
      const dy = ((px * sinT) + (py * cosT)) - ref2[i][1];
      err += (dx * dx) + (dy * dy);
    }
    return { cosT, sinT, err };
  };

  // Lock (shift, dir) alignments per role group at iter = 0
  const classes = [];
  for (const [, fList] of roleGroups.entries()) {
    const k = faces[fList[0]].length;
    const refProj = projectFace2D(fList[0], V).pts2;
    const members = [];
    for (const fi of fList) {
      const pts2 = projectFace2D(fi, V).pts2;
      let bestS = 0;
      let bestD = 1;
      let bestE = Infinity;
      for (const dir of [1, -1]) {
        for (let s = 0; s < k; s++) {
          const fit = fitO2At(pts2, refProj, s, dir);
          if (fit.err < bestE) {
            bestE = fit.err;
            bestS = s;
            bestD = dir;
          }
        }
      }
      members.push({ fi, shift: bestS, dir: bestD });
    }
    classes.push({ k, members });
  }

  for (let iter = 0; iter < Niter; iter++) {
    const nextV = Array.from({ length: nV }, () => [0, 0, 0]);
    const countV = new Int32Array(nV);

    for (const cls of classes) {
      const k = cls.k;
      const mLen = cls.members.length;
      const projs = cls.members.map(m => projectFace2D(m.fi, V));
      const ref2 = projs[0].pts2;
      const avg2 = Array.from({ length: k }, () => [0, 0]);
      const fits = [];

      for (let m = 0; m < mLen; m++) {
        const { shift, dir } = cls.members[m];
        const fit = fitO2At(projs[m].pts2, ref2, shift, dir);
        fits.push(fit);
        const { cosT, sinT } = fit;
        for (let i = 0; i < k; i++) {
          const idx = (shift + (dir * i) + (k * 10)) % k;
          const px = projs[m].pts2[idx][0];
          const py = dir * projs[m].pts2[idx][1];
          avg2[i][0] += ((px * cosT) - (py * sinT)) / mLen;
          avg2[i][1] += ((px * sinT) + (py * cosT)) / mLen;
        }
      }

      for (let m = 0; m < mLen; m++) {
        const { fi, shift, dir } = cls.members[m];
        const f = faces[fi];
        const { c, u, vAx } = projs[m];
        const { cosT, sinT } = fits[m];
        for (let i = 0; i < k; i++) {
          const idx = (shift + (dir * i) + (k * 10)) % k;
          const px = (avg2[i][0] * cosT) + (avg2[i][1] * sinT);
          const py = dir * ((-avg2[i][0] * sinT) + (avg2[i][1] * cosT));
          const target3D = add(c, add(mult(px, u), mult(py, vAx)));
          const vIdx = f[idx];
          nextV[vIdx] = add(nextV[vIdx], target3D);
          countV[vIdx]++;
        }
      }
    }

    for (let i = 0; i < nV; i++) {
      if (countV[i] > 0) {
        V[i] = tween(V[i], mult(1 / countV[i], nextV[i]), 0.6);
      }
    }
    V = applyReynolds(V, finalGroup);
    V = recenter(V, edges);
    V = rescale(V);
    const cCount = countClasses(V);
    if (cCount < bestClasses) {
      bestClasses = cCount;
      bestV = copyVecArray(V);
    }
  }

  const outPoly = new Polyhedron(bestV, poly.faces, poly.name);
  outPoly._parent = poly;
  outPoly._op = 'S';
  outPoly._opArgs = [Niter];
  outPoly.vertAnchors = bestV.map(v => v.slice());
  outPoly.faceAnchors = outPoly.centers();
  outPoly.faceRoles = roles.slice();
  return outPoly;
};


