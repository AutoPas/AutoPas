# [SCENARIO-CHANGE-TRIGGER] Copied from https://github.com/tum-pbs/VOLSIM/blob/dd4dbaa6e0ccc877a950cca02d8b9ba2bcb2a19b/src/eval_metrics_shallow_tb.py
# (MIT license, see volsim/LICENSE). All changes marked with [SCENARIO-CHANGE-TRIGGER].

import argparse # [SCENARIO-CHANGE-TRIGGER] added: data folders and split as command line arguments.
import os # [SCENARIO-CHANGE-TRIGGER] added: absolute paths and scenario folders.

from torch.utils.data import DataLoader

from volsim.logger import *
from volsim.params import *
from volsim.simulation_dataset import *
from volsim.metrics import *
from volsim.loss import *
from volsim.trainer import *


#torch.manual_seed(1)

# [SCENARIO-CHANGE-TRIGGER] changed: LPIPS and LSIM2D removed (disabled in volsim/metrics.py)
# Pearson distance added, as one more baseline with MSE.
#metrics = [Metric("MSE"), Metric("SSIM"), Metric("PSNR"), Metric("MI"), Metric("LPIPS"), Metric("LSIM2D"), ]
metrics = [Metric("MSE"), Metric("SSIM"), Metric("PSNR"), Metric("MI"), Metric("CORR"), ]

dataSize = 64
# [SCENARIO-CHANGE-TRIGGER] changed: AutoPas data instead of VolSiM's data.
#valSet = SimulationDataset("Validation", ["data/%d_train" % (dataSize)], dataMode="full",
#            filterSimDict={"smoke" : ["000000"], "liquid" : ["000000"],
#                        "advdiff":["000000", "000001", "000002"],
#                        "burgers":["000000", "000001", "000002"]},
#            split = {"Adv_" : "advdiff", "Bur_" : "burgers", "Liq_" : "liquid", "Smo_" : "smoke"},
#            #overfitCount=2,
#            printLevel="sim")

#testSet = SimulationDataset("Test", ["data/%d_test" % (dataSize)], dataMode="full",
#            split = {"AdvD" : "advdiff_dens", "LiqN" : "liquid_bgnoise", "JHTDB_iso" : "jhtdb_isotropic1024coarse",
#                    "JHTDB_cha" : "jhtdb_channel", "JHTDB_mhd" : "jhtdb_mhd1024", "JHTDB_rot" : "jhtdb_rotstrat4096",
#                    "JHTDB_tra" : "jhtdb_transition_bl", "SF" : "scalarflow_step13", "Sha" : "shapes", "Wav" : "waves"},
#            #overfitCount=2,
#            printLevel="sim")

parser = argparse.ArgumentParser(description="Spearman correlation of non-learned metrics (MSE, SSIM, PSNR, MI, CORR) on the sequences written by sequences.py write")
parser.add_argument("data_dirs", nargs="+",
                help="Folders written by sequences.py write, one per bin size, for example ~/thesis_data/sequences/8x8x8")
parser.add_argument("--val", nargs="+", required=True, help="Validation runs: part of the run name.")
parser.add_argument("--test", nargs="+", required=True, help="Test runs: part of the run name.")
args = parser.parse_args()
dataDirs = [os.path.abspath(d) for d in args.data_dirs]
scenarios = sorted({s for d in dataDirs for s in os.listdir(d) if os.path.isdir(os.path.join(d, s))})
split = {}
for d in dataDirs:
        binSize = os.path.basename(d) # e.g. 16x16x16
        split[binSize] = "/%s/" % binSize
        split.update({"%s_%s" % (binSize, s): "/%s/%s/" % (binSize, s)
                for s in scenarios if os.path.isdir(os.path.join(d, s))})
        
# Different split names for validation and test, otherwise writeFinalAccuracy (volsim/trainer.py, l. 333) fails on duplicate names.
valSplit = {"Val_" + name: path for name, path in split.items()}
testSplit = {"Test_" + name: path for name, path in split.items()}

valSet = SimulationDataset("Validation", dataDirs, dataMode="full",
        filterSimDict={s: args.val for s in scenarios}, split=valSplit, printLevel="sim")

testSet = SimulationDataset("Test", dataDirs, dataMode="full",
        filterSimDict={s: args.test for s in scenarios}, split=testSplit, printLevel="sim")


transVal = TransformsInference(normalize="single", order=0, params=Params(dataScaleInference=dataSize, dataConvertMode="none", dataNormQuant=1.0, dataNormMin=0.0, dataNormMax=255.0))
valSet.setDataTransform(transVal)
testSet.setDataTransform(transVal)
valSet.loadDistanceCoefficients("lin")
testSet.loadDistanceCoefficients("lin")
valSet.printDatasetInfo()
testSet.printDatasetInfo()

batch = 1
# [SCENARIO-CHANGE-TRIGGER] changed: num_workers=4 -> 0 (load in the main process).
#valLoader = DataLoader(valSet, batch_size=batch, shuffle=True, num_workers=4)
#testLoader = DataLoader(testSet, batch_size=batch, shuffle=True, num_workers=4)
valLoader = DataLoader(valSet, batch_size=batch, shuffle=True, num_workers=0)
testLoader = DataLoader(testSet, batch_size=batch, shuffle=True, num_workers=0)

for metric in metrics:
    print("\n"+metric.name)
    hp = Params(mBase=metric.mode, batch=batch, epochs=0, lrBase=0, lrAvg=0, lrDecFac=0, lrDecTimes=0, weightDecay=0, gradClip=0,
                lossFacMSE=1, lossFacPearsonCorr=1, lossOnlineMean=False, lossCorrAggregate=False, sampleSlicing=55,
                calibEpochs=0, dataAugmentation=False, dataNormQuant=1.0, dataNormMin=0.0, dataNormMax=255.0,
                dataCrop=0, dataScaleInference=dataSize, mLinInit=0, mLinDropout=False, mBaseInit="-",
                mFeatDist="-", mNormMode="-")
    metric.hp = hp

    logger = Logger("shallow/%d_%s" % (dataSize, metric.name), params=None, override=False, addNumber=True)

    criterion = CorrelationLoss(params=hp, useGPU=False)
    validator = Validator(metric, valLoader, criterion, logger.tfWriter, hp)
    tester = Tester(metric, testLoader, criterion, logger.tfWriter, hp)

    logger.setup(metric, None, None, valSet.split, testSet.split)

    validator.validationStep(hp.epochs, valSet.split, final=True)
    tester.testStep(hp.epochs, testSet.split, final=True)

    tester.writeFinalAccuracy(hp, validator.finalCorr)

    logger.close()