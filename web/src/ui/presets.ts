import type { PresetPair } from "../bio/types";
import type { Lang } from "./i18n";

export const BOS_D_5_EPITOPES = "8-14,18-20,43-47,55-70,124-128,151-162";

export interface LocalizedPresetPair {
  id: string;
  proteinAId: string;
  proteinBId: string;
  epitopesA: string;
  cs: {
    shortLabel: string;
    badge: string;
    proteinAName: string;
    proteinBName: string;
    description: string;
  };
  en: {
    shortLabel: string;
    badge: string;
    proteinAName: string;
    proteinBName: string;
    description: string;
  };
}

export const LOCALIZED_PRESETS: LocalizedPresetPair[] = [
  {
    id: "bosd5-soy",
    proteinAId: "P02754",
    proteinBId: "C6SY43",
    epitopesA: BOS_D_5_EPITOPES,
    cs: {
      shortLabel: "Bos d 5 vs Sójový lipokalin (C6SY43)",
      badge: "Kryptická 3D podobnost",
      proteinAName: "Bos d 5 (kravský beta-laktoglobulin)",
      proteinBName: "Sójový lipokalin (Glycine max, C6SY43)",
      description: "Nízká sekvenční shoda (< 20 %), ale stejný lipokalinový 3D záhyb (TM-score > 0.6).",
    },
    en: {
      shortLabel: "Bos d 5 vs Soy lipocalin (C6SY43)",
      badge: "Cryptic 3D similarity",
      proteinAName: "Bos d 5 (bovine beta-lactoglobulin)",
      proteinBName: "Soy lipocalin (Glycine max, C6SY43)",
      description: "Low sequence identity (< 20%), yet conserved lipocalin 3D fold (TM-score > 0.6).",
    },
  },
  {
    id: "bosd5-goat",
    proteinAId: "P02754",
    proteinBId: "P02756",
    epitopesA: BOS_D_5_EPITOPES,
    cs: {
      shortLabel: "Bos d 5 vs Koza Cap h 5 (P02756)",
      badge: "TP (~95 %)",
      proteinAName: "Bos d 5 (kravský beta-laktoglobulin)",
      proteinBName: "Cap h 5 (kozí beta-laktoglobulin)",
      description: "Vysoká sekvenční i strukturní shoda, silná klinická zkřížená reaktivita.",
    },
    en: {
      shortLabel: "Bos d 5 vs Goat Cap h 5 (P02756)",
      badge: "TP (~95%)",
      proteinAName: "Bos d 5 (bovine beta-lactoglobulin)",
      proteinBName: "Cap h 5 (goat beta-lactoglobulin)",
      description: "High sequence and structural identity; strong clinical cross-reactivity.",
    },
  },
  {
    id: "bosd5-donkey",
    proteinAId: "P02754",
    proteinBId: "P13613",
    epitopesA: BOS_D_5_EPITOPES,
    cs: {
      shortLabel: "Bos d 5 vs Oslí beta-LG I (P13613)",
      badge: "FP dle FAO/WHO",
      proteinAName: "Bos d 5 (kravský beta-laktoglobulin)",
      proteinBName: "Oslí beta-laktoglobulin I (Equus asinus)",
      description: "~57 % sekvenční shoda (FAO/WHO pozitivní), přesto přes 85 % pacientů toleruje.",
    },
    en: {
      shortLabel: "Bos d 5 vs Donkey beta-LG I (P13613)",
      badge: "FAO/WHO FP",
      proteinAName: "Bos d 5 (bovine beta-lactoglobulin)",
      proteinBName: "Donkey beta-lactoglobulin I (Equus asinus)",
      description: "~57% sequence identity (FAO/WHO positive), yet tolerated by >85% of CMA patients.",
    },
  },
  {
    id: "bosd5-glycodelin",
    proteinAId: "P02754",
    proteinBId: "P09466",
    epitopesA: BOS_D_5_EPITOPES,
    cs: {
      shortLabel: "Bos d 5 vs Lidský glykodelin (P09466)",
      badge: "Lidský FP",
      proteinAName: "Bos d 5 (kravský beta-laktoglobulin)",
      proteinBName: "Lidský glykodelin (PAEP)",
      description: "~44 % sekvenční shoda, vlastní lidský protein (0 % alergické reaktivity).",
    },
    en: {
      shortLabel: "Bos d 5 vs Human glycodelin (P09466)",
      badge: "Human FP",
      proteinAName: "Bos d 5 (bovine beta-lactoglobulin)",
      proteinBName: "Human glycodelin (PAEP)",
      description: "~44% sequence identity, endogenous human protein (0% allergic cross-reactivity).",
    },
  },
  {
    id: "bosd5-cat",
    proteinAId: "P02754",
    proteinBId: "Q5VFH6",
    epitopesA: BOS_D_5_EPITOPES,
    cs: {
      shortLabel: "Bos d 5 vs Kočičí Fel d 4 (Q5VFH6)",
      badge: "Savčí lipokalin",
      proteinAName: "Bos d 5 (kravský beta-laktoglobulin)",
      proteinBName: "Kočičí alergen Fel d 4",
      description: "Savčí lipokalin z jiného zdroje, sdílený 3D záhyb napříč řády.",
    },
    en: {
      shortLabel: "Bos d 5 vs Cat Fel d 4 (Q5VFH6)",
      badge: "Mammalian lipocalin",
      proteinAName: "Bos d 5 (bovine beta-lactoglobulin)",
      proteinBName: "Cat allergen Fel d 4",
      description: "Mammalian lipocalin from another source sharing the 3D fold across orders.",
    },
  },
  {
    id: "bosd5-dog",
    proteinAId: "P02754",
    proteinBId: "O18873",
    epitopesA: BOS_D_5_EPITOPES,
    cs: {
      shortLabel: "Bos d 5 vs Psí Can f 1 (O18873)",
      badge: "Savčí lipokalin",
      proteinAName: "Bos d 5 (kravský beta-laktoglobulin)",
      proteinBName: "Psí alergen Can f 1",
      description: "Hlavní psí lipokalinový alergen vs. kravský beta-laktoglobulin.",
    },
    en: {
      shortLabel: "Bos d 5 vs Dog Can f 1 (O18873)",
      badge: "Mammalian lipocalin",
      proteinAName: "Bos d 5 (bovine beta-lactoglobulin)",
      proteinBName: "Dog allergen Can f 1",
      description: "Major dog lipocalin allergen vs. bovine beta-lactoglobulin.",
    },
  },
  {
    id: "bosd4-camel",
    proteinAId: "P00711",
    proteinBId: "P00710",
    epitopesA: "",
    cs: {
      shortLabel: "Bos d 4 vs Velbloudí alpha-LA (P00710)",
      badge: "~69 % shoda",
      proteinAName: "Bos d 4 (kravský alfa-laktalbumin)",
      proteinBName: "Velbloudí alfa-laktalbumin",
      description: "Vyšší sekvenční shoda, ale klíčové změny v C-koncovém epitopu.",
    },
    en: {
      shortLabel: "Bos d 4 vs Camel alpha-LA (P00710)",
      badge: "~69% identity",
      proteinAName: "Bos d 4 (bovine alpha-lactalbumin)",
      proteinBName: "Camel alpha-lactalbumin",
      description: "High sequence identity, but key substitutions in the C-terminal epitope.",
    },
  },
  {
    id: "bosd4-lysozyme",
    proteinAId: "P00711",
    proteinBId: "P00698",
    epitopesA: "",
    cs: {
      shortLabel: "Bos d 4 vs Slepičí lysozym Gal d 4 (P00698)",
      badge: "Stejný 3D záhyb",
      proteinAName: "Bos d 4 (kravský alfa-laktalbumin)",
      proteinBName: "Slepičí lysozym C (Gal d 4)",
      description: "~37 % sekvenční shoda, konzervovaný 3D záhyb, klinicky 0 % zkřížené reaktivity.",
    },
    en: {
      shortLabel: "Bos d 4 vs Hen lysozyme Gal d 4 (P00698)",
      badge: "Conserved 3D fold",
      proteinAName: "Bos d 4 (bovine alpha-lactalbumin)",
      proteinBName: "Hen egg-white lysozyme C (Gal d 4)",
      description: "~37% sequence identity, conserved 3D fold, clinically 0% cross-reactivity.",
    },
  },
];

export function getPresetsForLang(lang: Lang): PresetPair[] {
  return LOCALIZED_PRESETS.map((p) => ({
    id: p.id,
    proteinAId: p.proteinAId,
    proteinBId: p.proteinBId,
    epitopesA: p.epitopesA,
    ...p[lang],
  }));
}

export const PRESET_PAIRS: PresetPair[] = getPresetsForLang("cs");
