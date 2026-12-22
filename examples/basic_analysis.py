# Author: Naveen Duhan
# Created: 2025-07-20

"""
Minimal zero-dependency CodonLens analysis example.
"""

from codonlens import AnalysisConfig, CodonAnalyzer, ReferenceManager, SequenceRecord, ValidationConfig

reference = ReferenceManager().get("uniform_standard")
analyzer = CodonAnalyzer(
    AnalysisConfig(validation=ValidationConfig()),
    reference=reference,
)
result = analyzer.analyze(SequenceRecord("example", "ATGGCTGCCGACTAA"))

print(result.identifier, result.metrics)
