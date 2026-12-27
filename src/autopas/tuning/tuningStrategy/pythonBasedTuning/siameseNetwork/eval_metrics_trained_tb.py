# [SCENARIO-CHANGE-TRIGGER] Copied from https://github.com/tum-pbs/VOLSIM/blob/dd4dbaa6e0ccc877a950cca02d8b9ba2bcb2a19b/src/eval_metrics_trained_tb.py
# (MIT license, see volsim/LICENSE). All changes marked with [SCENARIO-CHANGE-TRIGGER].

import argparse # [SCENARIO-CHANGE-TRIGGER] added: data folders and split as command line arguments.
import torch # [SCENARIO-CHANGE-TRIGGER] added
import os
from torch.utils.data import DataLoader

from volsim.logger import *
from volsim.params import *
from volsim.simulation_dataset import *
from volsim.distance_model import *
from volsim.loss import *
from volsim.trainer import *


os.environ["CUDA_VISIBLE_DEVICES"] = "0"
#torch.manual_seed(1)

# [SCENARIO-CHANGE-TRIGGER] changed: GPU only if there is one, AutoPas models and data from the command line instead of VolSiM's models.
#useGPU = True
#volsim = DistanceModel.load("models/VolSiM.pth", useGPU=useGPU)
#cnnTrained = DistanceModel.load("models/CNN_trained.pth", useGPU=useGPU)
#msRand = DistanceModel.load("models/MS_rand.pth", useGPU=useGPU)
#cnnRand = DistanceModel.load("models/CNN_rand.pth", useGPU=useGPU)
#msIdentity = DistanceModel.load("models/MS_identity.pth", useGPU=useGPU)
#msNoSkip = DistanceModel.load("models/MS_noSkip.pth", useGPU=useGPU)
#ms3Scales = DistanceModel.load("models/MS_3scales.pth", useGPU=useGPU)
#ms5Scales = DistanceModel.load("models/MS_5scales.pth", useGPU=useGPU)
#msAddedIso = DistanceModel.load("models/MS_addedIso.pth", useGPU=useGPU)
#msOnlyIso = DistanceModel.load("models/MS_onlyIso.pth", useGPU=useGPU)
#metrics = {"VolSiM":volsim, "CNN_trained":cnnTrained, "MS_rand":msRand, "CNN_rand":cnnRand,
#            "MS_identity":msIdentity, "MS_noSkip":msNoSkip, "MS_3scales":ms3Scales, "MS_5scales":ms5Scales,
#            "MS_addedIso":msAddedIso, "MS_onlyIso":msOnlyIso}

useGPU = torch.cuda.is_available()
parser = argparse.ArgumentParser(description="Spearman correlation of trained models on the sequences written by sequences.py write")
parser.add_argument("data_dirs", nargs="+",
                    help="Folders written by sequences.py write, one per bin size, for example ~/thesis_data/sequences/8x8x8")
parser.add_argument("--val", nargs="+", required=True, help="Validation runs: part of the run name.")
parser.add_argument("--test", nargs="+", required=True, help="Test runs: part of the run name.")
parser.add_argument("--models", nargs="+", required=True, help="Trained models, for example runs/VolSiM_00/Model.pth")
args = parser.parse_args()
metrics = {os.path.basename(os.path.dirname(os.path.abspath(p))): DistanceModel.load(p, useGPU=useGPU) for p in args.models}

dataSize = 64
# [SCENARIO-CHANGE-TRIGGER] changed: AutoPas data instead of VolSiM's data, read and split as in training.py.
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

valSet.printDatasetInfo()
testSet.printDatasetInfo()
valSet.loadDistanceCoefficients("lin")
testSet.loadDistanceCoefficients("lin")


for name in metrics.keys():
    print("\n"+name)
    model = metrics[name]
    hp = model.hp
    logger = Logger("trained/%d_%s" % (dataSize, name), params=hp, override=False, addNumber=True)

    transVal = TransformsInference(normalize="single", order=0, params=hp)
    valSet.setDataTransform(transVal)
    testSet.setDataTransform(transVal)

    # [SCENARIO-CHANGE-TRIGGER] changed: num_workers=4 -> 0 (load in the main process).
    #valLoader = DataLoader(valSet, batch_size=hp.batch, shuffle=True, num_workers=4)
    #testLoader = DataLoader(testSet, batch_size=hp.batch, shuffle=True, num_workers=4)
    valLoader = DataLoader(valSet, batch_size=hp.batch, shuffle=True, num_workers=0)
    testLoader = DataLoader(testSet, batch_size=hp.batch, shuffle=True, num_workers=0)

    criterion = CorrelationLoss(params=hp, useGPU=useGPU)
    validator = Validator(model, valLoader, criterion, logger.tfWriter, hp)
    tester = Tester(model, testLoader, criterion, logger.tfWriter, hp)

    logger.setup(model, None, None, valSet.split, testSet.split)

    validator.validationStep(0, valSet.split, final=True)
    tester.testStep(0, testSet.split, final=True)

    tester.writeFinalAccuracy(hp, validator.finalCorr)

    logger.close()
