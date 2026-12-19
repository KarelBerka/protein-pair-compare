import assert from "node:assert/strict";
import { AutoModel, AutoTokenizer } from "@huggingface/transformers";
import { computeConformalLayer, vennAbersPredict } from "../src/bio/conformal";
import { compareEcHierarchy, computeEnzymeLayer } from "../src/bio/enzyme";
import { extractMmcifMetadata, extractPdbMetadata, loadProtein } from "../src/bio/fetchProtein";
import { computePlmLayerFromEmbeddings, computeEbaMatrix, localPlmAlignment } from "../src/bio/plm";
import {
  computeSequenceLayer,
  longestExactKmer,
  parseResidueRanges,
  sanitizeForBlosum,
} from "../src/bio/sequence";
import { computeStructureLayer } from "../src/bio/structure";
import { computeZeropLayer } from "../src/bio/zerop";
import {
  tierBlosum,
  tierConformal,
  tierEcLevel,
  tierPlmEba,
  tierSeqIdentity,
  tierStructProx,
  tierTmScore,
  tierZeropCos,
} from "../src/ui/thresholds";
import { BOS_D_5_EPITOPES } from "../src/ui/presets";

async function runTests() {
  console.log("1. Testing sequence utilities...");
  assert.equal(sanitizeForBlosum("ACUOXZ*"), "ACCKXZ*");
  const epi = parseResidueRanges(BOS_D_5_EPITOPES);
  assert.equal(epi.has(8) && epi.has(14) && epi.has(162) && !epi.has(15), true);

  const km = longestExactKmer("AAALIVTQTMKBBB", "CCCLIVTQTMKDDD");
  assert.equal(km.longestExactLen, 8);
  assert.equal(km.longestExactSeq, "LIVTQTMK");
  assert.equal(km.exact8aaCount, 1);
  assert.equal(km.exact6aaCount, 3);

  console.log("2. Testing live AlphaFold fetch + sequence + TM-align on P02754 vs P02756...");
  const pBosD5 = await loadProtein("P02754", "Bos d 5", { trimSignal: true });
  const pCapH5 = await loadProtein("P02756", "Cap h 5", { trimSignal: true });
  assert.equal(pBosD5.seq.length, 162);
  assert.equal(pCapH5.seq.length, 162);

  const seqHigh = computeSequenceLayer(pBosD5.seq, pCapH5.seq);
  console.log(`   P02754 vs P02756 seq identity: ${seqHigh.globalIdentityMinlenPct.toFixed(1)}%`);
  assert.ok(seqHigh.globalIdentityMinlenPct > 90, "Expected > 90% identity for Bos d 5 vs Cap h 5");
  assert.equal(seqHigh.fao80.faoWho80aaPositive, true);

  const strHigh = computeStructureLayer(pBosD5, pCapH5, epi);
  console.log(
    `   P02754 vs P02756 TM-max=${strHigh.tmMax.toFixed(3)}, RMSD=${strHigh.rmsdA.toFixed(2)} A, aligned=${strHigh.alignedLen}`,
  );
  assert.ok(strHigh.tmMax > 0.9, `Expected tmMax > 0.90, got ${strHigh.tmMax}`);
  assert.ok(strHigh.rmsdA < 1.5, `Expected rmsdA < 1.5, got ${strHigh.rmsdA}`);
  assert.ok(strHigh.epitopeStats && !Number.isNaN(strHigh.epitopeStats.epitopeRmsdA));

  console.log("3. Testing cryptic 3D homology on P02754 vs C6SY43 (soy lipocalin)...");
  const pSoy = await loadProtein("C6SY43", "Soy lipocalin", { trimSignal: true });
  const seqCryptic = computeSequenceLayer(pBosD5.seq, pSoy.seq);
  console.log(
    `   P02754 vs C6SY43 seq identity=${seqCryptic.globalIdentityMinlenPct.toFixed(1)}%, FAO80=${seqCryptic.fao80.max80aaIdentityPct.toFixed(1)}%`,
  );
  assert.equal(seqCryptic.fao80.faoWho80aaPositive, false);

  const t0 = performance.now();
  const strCryptic = computeStructureLayer(pBosD5, pSoy, epi);
  const dt = performance.now() - t0;
  console.log(
    `   P02754 vs C6SY43 TM-max=${strCryptic.tmMax.toFixed(3)}, RMSD=${strCryptic.rmsdA.toFixed(2)} A, aligned=${strCryptic.alignedLen} (${dt.toFixed(0)} ms)`,
  );
  assert.ok(strCryptic.tmMax >= 0.55, `Expected tmMax >= 0.55 on P02754 vs C6SY43, got ${strCryptic.tmMax}`);

  console.log("4. Testing P00711 (Bos d 4) vs P00698 (Gal d 4 lysozyme)...");
  const pBosD4 = await loadProtein("P00711", "Bos d 4", { trimSignal: true });
  const pGalD4 = await loadProtein("P00698", "Gal d 4", { trimSignal: true });
  const strLacLyz = computeStructureLayer(pBosD4, pGalD4);
  console.log(
    `   P00711 vs P00698 TM-max=${strLacLyz.tmMax.toFixed(3)}, RMSD=${strLacLyz.rmsdA.toFixed(2)} A, aligned=${strLacLyz.alignedLen}`,
  );
  assert.ok(strLacLyz.tmMax >= 0.65, `Expected tmMax >= 0.65 on P00711 vs P00698, got ${strLacLyz.tmMax}`);

  console.log("5. Testing pLM layer (EBA + SW + Top-5 motifs + ESM-2 ONNX inference)...");
  const modelName = "Xenova/esm2_t6_8M_UR50D";
  const tok = await AutoTokenizer.from_pretrained(modelName);
  const mdl = await AutoModel.from_pretrained(modelName, { dtype: "q8" });

  const embed = async (seq: string) => {
    const inp = await tok(seq);
    const out = await mdl(inp);
    const tensor = out.last_hidden_state ?? out.logits;
    const dim = tensor.dims[2];
    const len = Math.min(seq.length, tensor.dims[1] - 2);
    const raw = tensor.data as Float32Array;
    const norm = new Float32Array(len * dim);
    for (let i = 0; i < len; i++) {
      const s = (i + 1) * dim;
      const dOff = i * dim;
      let sq = 0;
      for (let d = 0; d < dim; d++) sq += raw[s + d] * raw[s + d];
      const inv = 1 / Math.max(Math.sqrt(sq), 1e-12);
      for (let d = 0; d < dim; d++) norm[dOff + d] = raw[s + d] * inv;
    }
    return { norm, len, dim, kind: (out.last_hidden_state ? "last_hidden_state" : "logits_profile") as "last_hidden_state" | "logits_profile" };
  };

  const eA = await embed(pBosD5.seq);
  const eB = await embed(pSoy.seq);
  const plmRes = computePlmLayerFromEmbeddings({
    protA: pBosD5,
    protB: pSoy,
    structRes: strCryptic,
    embA: eA.norm,
    la: eA.len,
    embB: eB.norm,
    lb: eB.len,
    dim: eA.dim,
    modelName,
    embeddingKind: eA.kind,
    backend: "Node WASM",
    motifWindow: 10,
    epitopeSetA: epi,
  });
  console.log(
    `   ESM-2 P02754 vs C6SY43: dim=${plmRes.embeddingDim} (${plmRes.embeddingKind}), globalCos=${plmRes.globalCosine.toFixed(3)}, meanEBA=${plmRes.plmMeanEba.toFixed(2)}, motifs=${plmRes.motifs.length}, corrEbaStruct=${plmRes.corrEbaStruct.toFixed(3)}`,
  );
  assert.equal(plmRes.motifs.length, 5);
  assert.ok(plmRes.plmAlnLen > 0);

  // Sanity unit test for computeEbaMatrix & localPlmAlignment
  const cosSmall = new Float32Array([1, 0, 0, 0, 1, 0, 0, 0, 1]);
  const ebaSmall = computeEbaMatrix(cosSmall, 3, 3);
  const swSmall = localPlmAlignment(ebaSmall, 3, 3);
  assert.equal(swSmall.pairs.length, 3);

  console.log("6. Testing enzyme mode (EC hierarchy + UniProt active-site 3D RMSD on P00760 vs P00766)...");
  assert.equal(compareEcHierarchy(["3.4.21.4"], ["3.4.21.1"]).maxMatchLevel, 3);
  assert.equal(compareEcHierarchy(["1.1.1.27"], ["1.1.1.27"]).maxMatchLevel, 4);
  assert.equal(compareEcHierarchy([], ["3.4.21.4"]).maxMatchLevel, null);

  const pTrypsin = await loadProtein("P00760", "Trypsin", { trimSignal: true });
  const pChymo = await loadProtein("P00766", "Chymotrypsinogen A", { trimSignal: true });
  const strEnz = computeStructureLayer(pTrypsin, pChymo);
  const enzRes = computeEnzymeLayer(pTrypsin, pChymo, strEnz);
  console.log(
    `   P00760 vs P00766 EC L${enzRes.ec.maxMatchLevel}/4, active sites: ${enzRes.activeSiteStats?.conservedAa}/${enzRes.activeSiteStats?.alignedRes} (RMSD ${enzRes.activeSiteStats?.rmsdA.toFixed(2)} A)`,
  );
  assert.equal(enzRes.ec.maxMatchLevel, 3);
  assert.ok(enzRes.activeSiteStats && enzRes.activeSiteStats.alignedRes === 3);
  assert.equal(enzRes.activeSiteStats.conservedPct, 100);
  assert.ok(enzRes.activeSiteStats.rmsdA < 1.0);

  console.log("7. Testing 0p C-alpha alignment + Conformal Protein Retrieval (Doudna lab)...");
  const tZp = performance.now();
  const zpEnz = computeZeropLayer(pTrypsin, pChymo);
  const dtZp = performance.now() - tZp;
  console.log(
    `   0p P00760 vs P00766 (${dtZp.toFixed(1)} ms): swrev3d=${zpEnz.swrev3d.toFixed(1)}, LDDT=${zpEnz.lddt.toFixed(3)}, TM=${zpEnz.tmPath.toFixed(3)}, P(Fold)=${zpEnz.sva.fold.p.toFixed(3)}, P(Sfam)=${zpEnz.sva.sfam.p.toFixed(3)}, CRC=${zpEnz.passesCrcSfam}`,
  );
  assert.ok(zpEnz.swrev3d > 2500, `Expected swrev3d > 2500 on Trypsin vs Chymotrypsinogen, got ${zpEnz.swrev3d}`);
  assert.ok(zpEnz.lddt > 0.75, `Expected LDDT > 0.75, got ${zpEnz.lddt}`);
  assert.ok(zpEnz.sva.fold.p > 0.98 && zpEnz.sva.sfam.p > 0.9);
  assert.equal(zpEnz.passesCrcSfam, true);

  const zpCryptic = computeZeropLayer(pBosD5, pSoy);
  console.log(
    `   0p P02754 vs C6SY43: swrev3d=${zpCryptic.swrev3d.toFixed(1)}, LDDT=${zpCryptic.lddt.toFixed(3)}, P(Fold)=${zpCryptic.sva.fold.p.toFixed(3)}`,
  );
  assert.ok(zpCryptic.swrev3d > 100 && zpCryptic.sva.fold.p > 0.25);

  const cprEnz = computeConformalLayer(computeSequenceLayer(pTrypsin.seq, pChymo.seq), strEnz, null, "tm_max", 0.1);
  console.log(
    `   CPR P00760 vs P00766: P=${cprEnz.pCalibrated.toFixed(3)} [${cprEnz.p0.toFixed(3)}-${cprEnz.p1.toFixed(3)}], p=${cprEnz.pValue.toFixed(4)}, FDR=${cprEnz.passesFdr}`,
  );
  assert.ok(cprEnz.p0 <= cprEnz.pCalibrated && cprEnz.pCalibrated <= cprEnz.p1);
  assert.ok(cprEnz.pCalibrated > 0.9 && cprEnz.passesFdr);
  const vaSanity = vennAbersPredict([0.1, 0.2, 0.3, 0.7, 0.8, 0.9], [0, 0, 0, 1, 1, 1], 0.85);
  assert.ok(vaSanity.p0 >= 0 && vaSanity.p0 <= vaSanity.p1 && vaSanity.p1 <= 1);

  console.log("8. Testing Protein B-axis arrays and threshold color classifiers...");
  assert.equal(strEnz.nearestDist1dB.length, pChymo.seq.length);
  assert.equal(strEnz.alignedDist1dB.length, pChymo.seq.length);
  assert.equal(strEnz.alignedPairA.length, pChymo.seq.length);
  assert.equal(zpEnz.cosMatrix.length, pTrypsin.seq.length * pChymo.seq.length);
  assert.ok(enzRes.activeSiteResnumsB.size >= 3, "Expected UniProt active sites on Protein B (chymotrypsinogen)");
  assert.equal(tierSeqIdentity(45), "high");
  assert.equal(tierSeqIdentity(25), "mid");
  assert.equal(tierSeqIdentity(12), "low");
  assert.equal(tierBlosum(5), "high");
  assert.equal(tierBlosum(1), "mid");
  assert.equal(tierBlosum(-2), "low");
  assert.equal(tierTmScore(0.72), "high");
  assert.equal(tierTmScore(0.35), "mid");
  assert.equal(tierTmScore(0.12), "low");
  assert.equal(tierStructProx(0.8), "high");
  assert.equal(tierStructProx(0.6), "mid");
  assert.equal(tierStructProx(0.3), "low");
  assert.equal(tierPlmEba(2.5), "high");
  assert.equal(tierPlmEba(1.4), "mid");
  assert.equal(tierPlmEba(0.2), "low");
  assert.equal(tierZeropCos(0.65), "high");
  assert.equal(tierZeropCos(0.32), "mid");
  assert.equal(tierZeropCos(0.05), "low");
  assert.equal(tierConformal(0.95, true, true), "high");
  assert.equal(tierConformal(0.62, false, true), "mid");
  assert.equal(tierConformal(0.12, false, false), "low");
  assert.equal(tierEcLevel(3), "high");
  assert.equal(tierEcLevel(1), "mid");
  assert.equal(tierEcLevel(0), "low");
  assert.equal(tierEcLevel(null), "neutral");

  console.log("9. Testing automatic protein name extraction from PDB/mmCIF headers & UniProt...");
  const samplePdb = [
    "HEADER    ALLERGEN                                01-JAN-20   1XYZ",
    "TITLE     CRYSTAL STRUCTURE OF TEST PROTEIN",
    "COMPND    MOL_ID: 1;",
    "COMPND   2 MOLECULE: BETA-LACTOGLOBULIN;",
    "COMPND   3 CHAIN: A, B;",
    "SOURCE    MOL_ID: 1;",
    "SOURCE   2 ORGANISM_SCIENTIFIC: BOS TAURUS;",
  ].join("\n");
  const pdbMeta = extractPdbMetadata(samplePdb, "A");
  assert.equal(pdbMeta.name, "BETA-LACTOGLOBULIN");
  assert.equal(pdbMeta.organism, "BOS TAURUS");

  const titleOnlyPdb = "TITLE     MY FALLBACK PROTEIN\nTITLE    2 COMPLEX\n";
  assert.equal(extractPdbMetadata(titleOnlyPdb).name, "MY FALLBACK PROTEIN COMPLEX");

  const sampleCif = [
    "data_TEST",
    "loop_",
    "_entity.id",
    "_entity.type",
    "_entity.pdbx_description",
    "1 polymer 'Test hydrolase enzyme'",
    "2 non-polymer 'WATER'",
    "loop_",
    "_entity_poly.entity_id",
    "_entity_poly.pdbx_strand_id",
    "1 A,B",
    "loop_",
    "_entity_src_nat.entity_id",
    "_entity_src_nat.pdbx_organism_scientific",
    "1 'Gallus gallus'",
    "loop_",
    "_atom_site.group_PDB",
  ].join("\n");
  const cifMeta = extractMmcifMetadata(sampleCif, "B");
  assert.equal(cifMeta.name, "Test hydrolase enzyme");
  assert.equal(cifMeta.organism, "Gallus gallus");

  const p2r56 = await loadProtein("2R56:A", "");
  console.log(`   RCSB 2R56:A -> fullName='${p2r56.fullName}', organism='${p2r56.organism}'`);
  assert.ok(p2r56.fullName.toLowerCase().includes("beta-lactoglobulin"));
  assert.equal(p2r56.label, p2r56.fullName);
  assert.equal(p2r56.organism, "Bos taurus");

  const p00711 = await loadProtein("P00711", "");
  console.log(`   UniProt P00711 -> fullName='${p00711.fullName}'`);
  assert.ok(p00711.fullName.toLowerCase().includes("alpha-lactalbumin"));
  assert.equal(p00711.label, p00711.fullName);

  console.log("ALL BIO-CORE TESTS PASSED!");
}

runTests().catch((err) => {
  console.error("TEST FAILED:", err);
  process.exit(1);
});
