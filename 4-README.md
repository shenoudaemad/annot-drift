# annot-drift · إيه اللي اتغيّر بين نسختين من GENCODE

<div dir="rtl">

**لما تعيد تحليل ببيانات GENCODE جديدة، الأرقام بتتغيّر ومحدش بيعرف ليه. المقارنة الساذجة بين ملفين GTF بتقول إن 11,975 جين اتشالوا، والحقيقة إن 1,219 بس هما اللي اتشالوا: الباقي نفس الجينات بأرقام إصدار جديدة.**

الصفحة المنشورة بتعرض تقرير كامل لمقارنة GENCODE v44 مع v47: الجينات اللي اتشالت، واللي اتضافت، واللي إحداثياتها اتحركت، واللي اتغيّر اسمها، والمواضع اللي جين جديد غطى فيها جين قديم.

## جرّبه

**https://shenoudaemad.github.io/annot-drift/**

مفيش تركيب ومفيش حساب. الصفحة نتايج محسوبة مسبقاً من ملفين GTF العامّين.

## الأرقام (v44 → v47، إنسان)

| المقياس | الرقم |
|---|---|
| جينات "اتشالت" بمقارنة الـ ID كامل | **11,975** |
| جينات اتشالت فعلاً بعد شيل رقم الإصدار | **1,219** |
| نفس الجين برقم إصدار جديد | **10,756** |
| جينات موجودة في النسختين ومسافتها اتغيّرت | **9,420** |
| جينات اتغيّر اسمها | **614** |
| مواضع جين قديم اتغطّى فيها بنسبة ≥50% بجين جديد | **139** |

- الشيل تقريباً كله lncRNA: **1,165** من 1,219.
- الإضافة كمان lncRNA: **17,209** من 17,243.
- **1,362** جين اتغيّر نوعه (biotype).
- أمثلة على تغيير الأسماء: `LINC02904` → `LY6S-AS1`، `IRF1-AS1` → `CARINH`، `C5orf64` → `LINC03122`، `LEXM` → `CIMAP2`.

## الأدوات

```bash
python3 drift.py gencode.v44.basic.annotation.gtf.gz gencode.v47.basic.annotation.gtf.gz
```

بيطلع `drift.json` بمقارنة كاملة: الجينات اللي اتشالت واتضافت (بعد شيل رقم الإصدار، ومع الرقم الخام للمقارنة)، وتغيّر الإحداثيات مصنّف (إزاحة / تمديد / تقليم / إعادة تشكيل)، وتغيير الأسماء والأنواع، والمواضع المشتبهة في الدمج.

محتاج Python 3 بس، من غير أي مكتبة خارجية. الملفان بيتحمّلوا من مرآة EBI.

## الطريقة

1. بنقرا ملفين GTF ونبني منهم الجينات والنسخ (transcripts) والإكسونات.
2. **الهوية** هي الجزء الثابت من رقم الجين بعد شيل لاحقة الإصدار (`.1`, `.2` ...). ده أهم قرار في الأداة، وبيغيّر النتيجة عشرة أضعاف.
3. الإحداثيات: نفس الجين برقم مختلف في البداية أو النهاية = تحرّك، وبيتصنّف: إزاحة، تمديد، تقليم، إعادة تشكيل.
4. الدمج: جين اتشال ومساحته متغطية بنسبة 50% أو أكتر بجين جديد على نفس الكروموسوم.

## الحدود

- بيقارن مساحات الجينات ومجموعاتها، مش بنية الإكسونات ولا تسلسل النسخ. عدد النسخ بيظهر في الأرقام، مش في التحليل.
- اللي بنسميه "دمج" هو موضع جين جديد غطى جين قديم. التفسير البيولوجي مسؤوليتك.
- الصفحة فيها زوج واحد من الإصدارات. السكربت بياخد أي زوج.
- مفيش أي بيانات مرضى ولا أي ادعاء سريري. المدخلات ملفان عامّان من GENCODE.

## المصادر

[GENCODE v44 GTF](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.basic.annotation.gtf.gz) · [GENCODE v47 GTF](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/gencode.v47.basic.annotation.gtf.gz)

</div>

---

# annot-drift (English)

**Re-running an analysis against a new GENCODE release changes your numbers, and nobody can say which genes moved. A naive diff of two GTFs reports 11,975 genes retired; the real figure is 1,219, because 10,756 of them are the same gene with a new version suffix.**

The published page is a full drift report for GENCODE v44 against v47: genes retired, genes added, spans that moved, genes that were renamed, and loci where a new gene now covers an old one.

![annot-drift report](screenshot.png)

## Try it

**https://shenoudaemad.github.io/annot-drift/** — no install, no account. The page is precomputed from two public GTFs.

## Numbers (v44 → v47, human)

| Measure | Value |
|---|---|
| genes "retired" by a full-ID diff | **11,975** |
| genes actually retired, version-aware | **1,219** |
| same gene, new version suffix | **10,756** |
| genes in both releases whose span moved | **9,420** |
| genes renamed | **614** |
| retired loci now covered ≥50% by a new gene | **139** |

- Retirements are almost all lncRNA: **1,165** of 1,219.
- Additions are too: **17,209** of 17,243.
- **1,362** genes changed biotype.
- Rename examples: `LINC02904` → `LY6S-AS1`, `IRF1-AS1` → `CARINH`, `C5orf64` → `LINC03122`, `LEXM` → `CIMAP2`.

## Tool

```bash
python3 drift.py gencode.v44.basic.annotation.gtf.gz gencode.v47.basic.annotation.gtf.gz
```

Writes `drift.json`: retired and added genes (both version-aware and raw full-ID, so you can see the difference), classified span changes (shifted / extended / trimmed / reshaped), renames, biotype changes, and merge candidates. Python 3 only, no third-party packages. Inputs come from the EBI mirror.

## Method

1. Parse both GTFs into genes, transcripts and exons.
2. **Identity** is the stable part of the gene ID with the version suffix stripped. This is the decision that changes the answer tenfold, so the tool reports both numbers.
3. Coordinates: same stable ID with a different start or end is a move, classified as shifted, extended, trimmed or reshaped.
4. Merges: a retired gene whose span is at least 50% covered by a gene added in the new release, on the same chromosome.

## What it does not do

- It compares gene spans and gene sets, not exon structure or transcript sequence. Transcript counts appear in the numbers, not in the analysis.
- What it calls a merge is a new gene covering an old locus. The biological reading is yours.
- The page covers one release pair. The script takes any pair of GENCODE GTFs.
- No patient data and no clinical claim. Inputs are two public GENCODE files.

## Sources

[GENCODE v44 GTF](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.basic.annotation.gtf.gz) · [GENCODE v47 GTF](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/gencode.v47.basic.annotation.gtf.gz)
