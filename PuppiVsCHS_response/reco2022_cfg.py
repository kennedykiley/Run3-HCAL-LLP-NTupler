# Re-reconstruct 2022 DisplacedJet RAW exactly as the ntupler does for the analysis
# (python/DisplacedHcalJetNTuplizer.py: CMSSW_13_2_0, era Run3, RAW2DIGI+L1Reco+RECO,
#  GT 124X_dataRun3_Prompt_v4 (v10 for 2022G), HLT_*L1SingleLLPJet* filter, 2022 golden JSON),
# and keep only what InspectPuppiVsCHS_response.py needs (CHS/PUPPI jets, rho, vertices).
#
#   cmsRun reco2022_cfg.py inputFiles=/store/data/Run2022D/DisplacedJet/RAW/v1/... out=reco.root maxEvents=-1
import os
import FWCore.ParameterSet.Config as cms
from FWCore.ParameterSet.VarParsing import VarParsing
from Configuration.Eras.Era_Run3_cff import Run3

options = VarParsing('analysis')
options.register('globalTag', '124X_dataRun3_Prompt_v4', VarParsing.multiplicity.singleton, VarParsing.varType.string,
                 "124X_dataRun3_Prompt_v4 for 2022C-F, 124X_dataRun3_Prompt_v10 for 2022G (as in the ntupler)")
options.register('out', 'reco2022.root', VarParsing.multiplicity.singleton, VarParsing.varType.string, "output EDM file")
options.register('redirector', 'root://cms-xrd-global.cern.ch/', VarParsing.multiplicity.singleton, VarParsing.varType.string, "")
options.parseArguments()

process = cms.Process('RERECO', Run3)
process.load('Configuration.StandardSequences.Services_cff')
process.load('FWCore.MessageService.MessageLogger_cfi')
process.load('Configuration.EventContent.EventContent_cff')
process.load('Configuration.StandardSequences.GeometryRecoDB_cff')
process.load('Configuration.StandardSequences.MagneticField_cff')
process.load('Configuration.StandardSequences.RawToDigi_Data_cff')
process.load('Configuration.StandardSequences.L1Reco_cff')
process.load('Configuration.StandardSequences.Reconstruction_Data_cff')
process.load('Configuration.StandardSequences.EndOfProcess_cff')
process.load('Configuration.StandardSequences.FrontierConditions_GlobalTag_cff')
process.MessageLogger.cerr.FwkReport.reportEvery = 100

process.maxEvents = cms.untracked.PSet(input=cms.untracked.int32(options.maxEvents))
files = [options.redirector + f if f.startswith('/store/') else f for f in options.inputFiles]
process.source = cms.Source("PoolSource", fileNames=cms.untracked.vstring(files))

golden = os.path.join(os.path.dirname(os.path.abspath(__file__)), "Cert_Collisions2022_355100_362760_Golden.json")  # local copy of the 2022 golden JSON (EOS is not mounted on all batch nodes)
if os.path.exists(golden):
    from FWCore.PythonUtilities.LumiList import LumiList
    process.source.lumisToProcess = LumiList(filename=golden).getVLuminosityBlockRange()
else:
    print("WARNING: golden JSON not readable here, processing all lumis")

from Configuration.AlCa.GlobalTag import GlobalTag
process.GlobalTag = GlobalTag(process.GlobalTag, options.globalTag, '')

process.hltFilter = cms.EDFilter("HLTHighLevel",
    TriggerResultsTag=cms.InputTag("TriggerResults", "", "HLT"),
    HLTPaths=cms.vstring("HLT_*L1SingleLLPJet*"),
    andOr=cms.bool(True), throw=cms.bool(False))

process.raw2digi_step = cms.Path(process.hltFilter * process.RawToDigi)
process.L1Reco_step = cms.Path(process.hltFilter * process.L1Reco)
process.reconstruction_step = cms.Path(process.hltFilter * process.reconstruction)

process.output = cms.OutputModule("PoolOutputModule",
    fileName=cms.untracked.string(options.out),
    SelectEvents=cms.untracked.PSet(SelectEvents=cms.vstring('reconstruction_step')),
    outputCommands=cms.untracked.vstring(
        'drop *',
        'keep recoPFJets_ak4PFJetsCHS_*_RERECO',
        'keep recoPFJets_ak4PFJetsPuppi_*_RERECO',
        'keep double_fixedGridRhoFastjetAll_*_RERECO',
        'keep recoVertexs_offlinePrimaryVertices_*_RERECO',
    ),
)
process.output_step = cms.EndPath(process.output)
process.schedule = cms.Schedule(process.raw2digi_step, process.L1Reco_step, process.reconstruction_step,
                                process.output_step)
process.options.numberOfThreads = 2
process.options.numberOfStreams = 0
process.options.wantSummary = True
