# [SCENARIO-CHANGE-TRIGGER] Copied from https://github.com/tum-pbs/VOLSIM/blob/dd4dbaa6e0ccc877a950cca02d8b9ba2bcb2a19b/src/training.py
# (MIT license, see volsim/LICENSE). All changes marked [SCENARIO-CHANGE-TRIGGER].

import os
import argparse # [SCENARIO-CHANGE-TRIGGER] added: data folder and split as command line arguments
import torch
from torch.utils.data import DataLoader

from volsim.logger import *
from volsim.params import *
from volsim.simulation_dataset import *
from volsim.distance_model import *
from volsim.loss import *
from volsim.trainer import *
from volsim.lr_policies import *

if __name__ == '__main__':
    # [SCENARIO-CHANGE-TRIGGER] changed: use the GPU only if there is one.
    #useGPU = True
    useGPU = torch.cuda.is_available()
    gpuID = "0"

    #torch.manual_seed(1)

    modelName = "VolSiM"
    hp = Params(batch=1, epochs=40, lrBase=0.00010, lrDecFac=1.0, lrDecTimes=1.0, weightDecay=0.0,
                gtDistMode="fit2", corHistoryMode="spearman", lossFacPearsonCorr=0.7, lossFacMSE=1.0,
                lossOnlineMean=True, lossCorrAggregate=True, sampleSlicing=55, dataAugmentation=True, dataCrop=64,
                dataCropRandom=False, dataScaleInference=64, dataConvertMode="none", mBase="multiScaleSkip_16_1",
                mFeatDist="L2Sqrt", mLinInit=0.05, mLinDropout=True, mNormMode="normMeanLayerGlobal")

    #modelName = "CNN_trained"
    #hp = Params(batch=1, epochs=40, lrBase=0.00010, lrDecFac=1.0, lrDecTimes=1.0, weightDecay=0.0,
    #            gtDistMode="fit2", corHistoryMode="spearman", lossFacPearsonCorr=0.7, lossFacMSE=1.0,
    #            lossOnlineMean=True, lossCorrAggregate=True, sampleSlicing=55, dataAugmentation=True, dataCrop=64,
    #            dataCropRandom=False, dataScaleInference=64, dataConvertMode="none", mBase="alex_5_1",
    #            mFeatDist="L2Sqrt", mLinInit=0.05, mLinDropout=True, mNormMode="normMeanLayerGlobal")

    #modelName = "MS_identity"
    #hp = Params(batch=1, epochs=40, lrBase=0.00010, lrDecFac=1.0, lrDecTimes=1.0, weightDecay=0.0,
    #            gtDistMode="lin", corHistoryMode="spearman", lossFacPearsonCorr=0.7, lossFacMSE=1.0,
    #            lossOnlineMean=True, lossCorrAggregate=True, sampleSlicing=55, dataAugmentation=True, dataCrop=64,
    #            dataCropRandom=False, dataScaleInference=64, dataConvertMode="none", mBase="multiScaleSkip_16_1",
    #            mFeatDist="L2Sqrt", mLinInit=0.05, mLinDropout=True, mNormMode="normMeanLayerGlobal")

    #modelName = "MS_noSkip"
    #hp = Params(batch=1, epochs=40, lrBase=0.00010, lrDecFac=1.0, lrDecTimes=1.0, weightDecay=0.0,
    #            gtDistMode="fit2", corHistoryMode="spearman", lossFacPearsonCorr=0.7, lossFacMSE=1.0,
    #            lossOnlineMean=True, lossCorrAggregate=True, sampleSlicing=55, dataAugmentation=True, dataCrop=64,
    #            dataCropRandom=False, dataScaleInference=64, dataConvertMode="none", mBase="multiScale_16_1",
    #            mFeatDist="L2Sqrt", mLinInit=0.05, mLinDropout=True, mNormMode="normMeanLayerGlobal")

    #modelName = "MS_3scales"
    #hp = Params(batch=1, epochs=40, lrBase=0.00010, lrDecFac=1.0, lrDecTimes=1.0, weightDecay=0.0,
    #            gtDistMode="fit2", corHistoryMode="spearman", lossFacPearsonCorr=0.7, lossFacMSE=1.0,
    #            lossOnlineMean=True, lossCorrAggregate=True, sampleSlicing=55, dataAugmentation=True, dataCrop=64,
    #            dataCropRandom=False, dataScaleInference=64, dataConvertMode="none", mBase="multiScaleSkip_12_1",
    #            mFeatDist="L2Sqrt", mLinInit=0.05, mLinDropout=True, mNormMode="normMeanLayerGlobal")

    #modelName = "MS_5scales"
    #hp = Params(batch=1, epochs=40, lrBase=0.00010, lrDecFac=1.0, lrDecTimes=1.0, weightDecay=0.0,
    #            gtDistMode="fit2", corHistoryMode="spearman", lossFacPearsonCorr=0.7, lossFacMSE=1.0,
    #            lossOnlineMean=True, lossCorrAggregate=True, sampleSlicing=55, dataAugmentation=True, dataCrop=64,
    #            dataCropRandom=False, dataScaleInference=64, dataConvertMode="none", mBase="multiScaleSkip_20_1",
    #            mFeatDist="L2Sqrt", mLinInit=0.05, mLinDropout=True, mNormMode="normMeanLayerGlobal")


    # [SCENARIO-CHANGE-TRIGGER] changed: our data instead of VolSiM's data/64_train and data/64_test. One data folder
    # per bin size from the command line (like --results-dir of randomForest/train.py), for example <out>/8x8x8 and <out>/64x64x64,
    # all written by sequences.py as 64x64x64 network input.
    # The runs are split by name into training, validation and test data (--val, --test), the same in every folder. The paths are made absolute,
    # so that they match the keys in distance_coefficients.json.
    #dataSize = 64
    #trainSet = SimulationDataset("Training", ["data/%d_train" % (dataSize)], dataMode="full",
    #            filterSimDict={"smoke" : ["000000"], "liquid" : ["000000"],
    #                        "advdiff":["000000", "000001", "000002"],
    #                        "burgers":["000000", "000001", "000002"]},
    #            excludeFilterSim=True,
    #            #overfitCount=2,
    #            printLevel="sim")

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
    parser = argparse.ArgumentParser(description="Train VolSiM on the sequences written by sequences.py write")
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

    trainSet = SimulationDataset("Training", dataDirs, dataMode="full",
        filterSimDict={s: args.val + args.test for s in scenarios}, excludeFilterSim=True, printLevel="sim")
    
    valSet = SimulationDataset("Validation", dataDirs, dataMode="full",
        filterSimDict={s: args.val for s in scenarios}, split=valSplit, printLevel="sim")
    
    testSet = SimulationDataset("Test", dataDirs, dataMode="full",
        filterSimDict={s: args.test for s in scenarios}, split=testSplit, printLevel="sim")


def train(modelName:str, trainSet:SimulationDataset, valSet:SimulationDataset, testSet:SimulationDataset,
            hp:Params, useGPU:bool=True, gpuID:str="0"):

    # SETUP FOR DATA AND MODEL
    os.environ["CUDA_VISIBLE_DEVICES"] = gpuID
    logger = Logger(modelName, hp, addNumber=True, addDate=False)

    transTrain = TransformsTrain(permuteIndex=True, normalize="single", params=hp)
    transVal = TransformsInference(normalize="single", order=0, params=hp)
    trainSet.setDataTransform(transTrain)
    valSet.setDataTransform(transVal)
    testSet.setDataTransform(transVal)
    trainSet.loadDistanceCoefficients(hp.gtDistMode)
    valSet.loadDistanceCoefficients("lin")
    testSet.loadDistanceCoefficients("lin")
    trainSet.printDatasetInfo()
    valSet.printDatasetInfo()
    testSet.printDatasetInfo()

    trainLoader = DataLoader(trainSet, batch_size=hp.batch, shuffle=True, num_workers=3)
    valLoader = DataLoader(valSet, batch_size=hp.batch, shuffle=True, num_workers=3)
    testLoader = DataLoader(testSet, batch_size=hp.batch, shuffle=True, num_workers=3)

    model = DistanceModel(modelParams=hp, useGPU=useGPU)
    model.printModelInfo()

    criterion = CorrelationLoss(params=hp, useGPU=useGPU)
    optimizer = torch.optim.Adam(model.parameters(), lr=hp.lrBase, weight_decay=hp.weightDecay)

    lrScheduler = torch.optim.lr_scheduler.LambdaLR(optimizer, lr_lambda=LrDecayPolicy(hp.lrDecFac, hp.lrDecTimes, hp.epochs))
    trainer = Trainer(model, trainLoader, optimizer, criterion, logger.tfWriter, hp, 1, False, False)
    validator = Validator(model, valLoader, criterion, logger.tfWriter, hp)
    tester = Tester(model, testLoader, criterion, logger.tfWriter, hp)

    logger.setup(model, optimizer, lrScheduler, valSet.split, testSet.split)

    # ACTUAL TRAINING
    print('Starting Training')

    if hp.mNormMode != "normUnit":
        trainer.normCalibration(hp.calibEpochs, hp.calibIgnore, stopEarly=0)

    validator.validationStep(0, valSet.split, stepInterval=1)
    tester.testStep(0, testSet.split, stepInterval=1)

    logger.saveTrainState(0, milestone=True)
    logger.saveTrainState(0)

    for epoch in range(0, hp.epochs):
        trainer.trainingStep(epoch)
        lrScheduler.step()
        logger.saveTrainState(epoch)

        if epoch != hp.epochs-1:
            validator.validationStep(epoch, valSet.split, stepInterval=1)
            tester.testStep(epoch, testSet.split, stepInterval=1)
            logger.saveTrainState(epoch, milestone=True)

    validator.validationStep(hp.epochs, valSet.split, final=True, stepInterval=1)
    tester.testStep(hp.epochs, testSet.split, final=True, stepInterval=1)

    print('Finished Training')
    tester.writeFinalAccuracy(hp, validator.finalCorr)
    logger.close()



if __name__ == '__main__':
    train(modelName, trainSet, valSet, testSet, hp, useGPU=useGPU, gpuID=gpuID) #type:ignore