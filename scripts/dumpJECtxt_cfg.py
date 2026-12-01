# Dump JEC payloads from a local SQLite DB into the standard JEC text-file format,
# so they can be used in FWLite (FactorizedJetCorrector) without running the ntupler.
#
# Usage (text files are written to the current directory):
#   mkdir -p data/JEC_JER/txt && cd data/JEC_JER/txt
#   cmsRun ../../../scripts/dumpJECtxt_cfg.py jecTag=Summer23Prompt23_V3_MC
#   cmsRun ../../../scripts/dumpJECtxt_cfg.py jecTag=Summer23Prompt23_V3_MC jetType=AK4PFPuppi
#
# Output files: <tag>_<level>_<jetType>.txt, e.g. Summer23Prompt23_V3_MC_L2Relative_AK4PFchs.txt

import os
import FWCore.ParameterSet.Config as cms
from FWCore.ParameterSet.VarParsing import VarParsing
from CondCore.CondDB.CondDB_cfi import CondDB

options = VarParsing('analysis')
options.register('jecTag', '', VarParsing.multiplicity.singleton, VarParsing.varType.string,
                 "JEC tag, e.g. Summer23Prompt23_V3_MC (must match <tag>.db)")
options.register('jetType', 'AK4PFchs', VarParsing.multiplicity.singleton, VarParsing.varType.string,
                 "Payload label: AK4PFchs or AK4PFPuppi")
options.register('dbDir', '', VarParsing.multiplicity.singleton, VarParsing.varType.string,
                 "Directory holding the .db files (default: data/JEC_JER/JECDatabase/SQLiteFiles in this package)")
options.parseArguments()

if not options.jecTag:
    raise RuntimeError("Please pass jecTag=<JEC tag>")

dbDir = options.dbDir or os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                      '..', 'data', 'JEC_JER', 'JECDatabase', 'SQLiteFiles')
dbFile = os.path.join(os.path.abspath(dbDir), options.jecTag + '.db')
if not os.path.exists(dbFile):
    raise RuntimeError("JEC DB file not found: " + dbFile)

process = cms.Process("JECdump")
process.load("FWCore.MessageService.MessageLogger_cfi")
process.maxEvents = cms.untracked.PSet(input=cms.untracked.int32(1))
process.source = cms.Source("EmptySource")

process.jec = cms.ESSource('PoolDBESSource',
    CondDB.clone(connect=cms.string('sqlite_file:' + dbFile)),
    toGet=cms.VPSet(cms.PSet(
        record=cms.string('JetCorrectionsRecord'),
        tag=cms.string('JetCorrectorParametersCollection_' + options.jecTag + '_' + options.jetType),
        label=cms.untracked.string(options.jetType),
    )),
)

process.dump = cms.EDAnalyzer('JetCorrectorDBReader',
    payloadName=cms.untracked.string(options.jetType),
    globalTag=cms.untracked.string(options.jecTag),
    printScreen=cms.untracked.bool(False),
    createTextFile=cms.untracked.bool(True),
)

process.p = cms.Path(process.dump)
