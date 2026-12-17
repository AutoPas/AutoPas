# [SCENARIO-CHANGE-TRIGGER] Copied from https://github.com/tum-pbs/VOLSIM/blob/dd4dbaa6e0ccc877a950cca02d8b9ba2bcb2a19b/src/compute_nonlinear_dist_coef.py
# (MIT license, see volsim/LICENSE). All changes marked with [SCENARIO-CHANGE-TRIGGER].

import numpy as np
import torch
from scipy.optimize import curve_fit
import hashlib, json
import argparse # [SCENARIO-CHANGE-TRIGGER] added: the data folder is a command line argument
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

from volsim.simulation_dataset import *
from volsim.metrics import *

plt.rcParams['pdf.fonttype'] = 42 # prevent type3 fonts in matplotlib output files
plt.rcParams['ps.fonttype'] = 42

#torch.manual_seed(2)

# [SCENARIO-CHANGE-TRIGGER] changed: 64 -> 0, so no resize in TransformsInference: the grids keep the size written by sequences.py write, as in training.py.
#inputScale = 64
inputScale = 0

savePDF = "NonlinearCoefficients"
writeJSON = True
plot = False

corr = Metric("CORR")
mse = Metric("MSE")

# [SCENARIO-CHANGE-TRIGGER] changed: one data folder from the command line (like --results-dir of randomForest/train.py) instead of data/64_train and data/64_test.
# It holds all runs, training.py splits them by run. The path is made absolute, so that the keys in distance_coefficients.json match the paths in training.py.
#dataSets = [
#    SimulationDataset("Train", ["data/%d_train" % inputScale], dataMode="full", printLevel="sim"),#, overfitCount=2),
#    SimulationDataset("Test", ["data/%d_test" % inputScale], dataMode="full", printLevel="sim"),#, overfitCount=2),
#]
parser = argparse.ArgumentParser(description="Fit the coefficient c of every sequence (Kohl et al. 2023, Eq. 3)")
parser.add_argument("data_dir", help="Folder written by sequences.py write")
dataDir = os.path.abspath(parser.parse_args().data_dir)
dataSets = [
    SimulationDataset("Train", [dataDir], dataMode="full", printLevel="sim"),
]
plotIdxs = [0,1]


def logFuncA(x, coef):
    return np.log((10**coef) * x + 1) / np.log(10**coef + 1)

def logFuncB(x, coef1, coef2):
    return np.log((10**coef1) * x + 1) / coef2

def logFuncC(x, coef):
    return np.log(coef * x + 1) / np.log(coef + 1)

transforms = TransformsInference(normalize="single", order=0, params=Params(dataScaleInference=inputScale, dataConvertMode="none", dataNormQuant=1.0, dataNormMin=-1.0, dataNormMax=1.0))
dataLoaders = []

for dataSet in dataSets:
    dataSet.setDataTransform(transforms)
    dataSet.printDatasetInfo()
    # [SCENARIO-CHANGE-TRIGGER] changed: num_workers 4 -> 0 (load in the main process). Since Python 3.14 the default start method on Linux
    # is forkserver instead of fork, so worker processes re-run this script, which has no if __name__ = "__main__" guard, and crash.
    # Our grid is small, so loading without workers costs no time.
    #dataLoaders += [DataLoader(dataSet, batch_size=1, shuffle=False, num_workers=4)]
    dataLoaders += [DataLoader(dataSet, batch_size=1, shuffle=False, num_workers=0)]



# Caching
hashStr = hashlib.sha1(savePDF.encode()).hexdigest()[:6]

cachePath = ".cache"
if not os.path.isdir(cachePath):
    os.makedirs(cachePath)
files = os.listdir(cachePath)
cached = None

for f in files:
    if hashStr in f:
        cached = os.path.join(cachePath, f)
        break
# [SCENARIO-CHANGE-TRIGGER] added: always recompute, never load the cache. The cache file has the same name for every data folder
# (its hash only depends on savePDF), so a second call with another folder (for example 16x16x16 after 8x8x8) would load the old coefficients
# and not write distance_coefficients.json into the new folder.
cached = None

if cached:
    print("Re-using cached coefficients: %s\n" % (hashStr))
    loadDict = torch.load(cached)
    allDistsCorr1 = loadDict["allDistsCorr1"]
    allDistsCorr2 = loadDict["allDistsCorr2"]
    allDistsMSE = loadDict["allDistsMSE"]
    allCoefs1 = loadDict["allCoefs1"]
    allCoefs2 = loadDict["allCoefs2"]
else:
    print("Starting coefficient computation...")

    allDistsCorr1 = {}
    allDistsCorr2 = {}
    allDistsMSE = {}
    allCoefs1 = {}
    allCoefs2 = {}

    for d in range(len(dataSets)):
        coefs1 = {}
        coefs2 = {}

        for s, sample in enumerate(dataLoaders[d], 0):
            key = sample["path"][0]

            sample["idxMin"] = 0
            sample["idxMax"] = 10
            distCorr = corr(sample)[0].numpy()
            distMSE = mse(sample)[0].numpy()
            allDistsMSE[key] = distMSE

            xVals = sample["distance"][0, 0:10].numpy()

            # fit 1
            dMax = np.max(distCorr)
            distCorr1 = distCorr / dMax
            allDistsCorr1[key] = distCorr1

            optCoef1, _ = curve_fit(logFuncA, xVals, distCorr1, p0=0.1)
            coefs1[key] = [optCoef1[0]]
            allCoefs1[key] = [optCoef1[0]]

            # fit 2
            dMax = np.max(distCorr)
            dMin = np.min(distCorr)
            distCorr2 = (distCorr - dMin) / (dMax - dMin)
            allDistsCorr2[key] = distCorr2

            optCoef2, _ = curve_fit(logFuncA, xVals, distCorr2, p0=0.1)
            coefs2[key] = [optCoef2[0]]
            allCoefs2[key] = [optCoef2[0]]

            print(sample["path"])
            #print(dist)
            #print(xVals)
            #print(logFunc(xVals, optCoef))
            #print(optCoef, var)

        if writeJSON:
            #jsonFile = "%s/distance_coefficients_old.json" % (dataSets[d].dataDirs[0])
            #json.dump(coefs1, open(jsonFile, "w"), indent=2)

            jsonFile = "%s/distance_coefficients.json" % (dataSets[d].dataDirs[0])
            json.dump(coefs2, open(jsonFile, "w"), indent=2)

            print("Coefficient dictionaries written to %s" % dataSets[d].dataDirs[0])
        print("")

    saveDict = {}
    saveDict["allDistsCorr1"] = allDistsCorr1
    saveDict["allDistsCorr2"] = allDistsCorr2
    saveDict["allDistsMSE"] = allDistsMSE
    saveDict["allCoefs1"] = allCoefs1
    saveDict["allCoefs2"] = allCoefs2
    torch.save(saveDict, os.path.join(cachePath, "nonlinearCoefficients_%s.cache" % hashStr))


if plot:
    # Plotting
    pdf = PdfPages("results/" + savePDF + ".pdf")

    for d in range(len(dataSets)):
        for idx in [0,1]:
            sample = dataSets[d][idx]
            key = sample["path"]
            data = sample["data"].permute(0,2,3,4,1).cpu().numpy()

            xVals = np.arange(0.1,1.01,0.1)
            distCorr1 = allDistsCorr1[key]
            distCorr2 = allDistsCorr2[key]
            distMSE = allDistsMSE[key]
            optCoef1 = allCoefs1[key]
            optCoef2 = allCoefs2[key]

            # plot distance curves and coefficients
            fig, ax = plt.subplots(1,1, figsize=(7.0,3.0), dpi=200, tight_layout=True)

            ax.plot(xVals, xVals, label="Linear distances", color="0.6", marker=".")
            ax.plot(xVals, distMSE / np.max(distMSE), label="MSE / max(MSE)", color="0.1", marker=".")

            samples = np.arange(0,1,0.01)
            distCorrFine1 = logFuncA(samples, optCoef1[0])
            distCorrCoarse1 = logFuncA(xVals, optCoef1[0])
            ax.plot(xVals, distCorr1, label="Correlation / max(Correlation)", color="r", marker=".")
            ax.plot(samples, distCorrFine1, label="Fit 1: $log(10^c * x + 1) / log(10^c + 1)$", color="orange", linestyle="dotted")
            ax.scatter(xVals, distCorrCoarse1, label="", color="orange", marker="x")

            distCorrFine2 = logFuncA(samples, optCoef2[0])
            distCorrCoarse2 = logFuncA(xVals, optCoef2[0])
            ax.plot(xVals, distCorr2, label="Correlation (normalized)", color="darkgreen", marker=".")
            ax.plot(samples, distCorrFine2, label="Fit 2: $log(10^c * x + 1) / log(10^c + 1)$", color="lightgreen", linestyle="dotted")
            ax.scatter(xVals, distCorrCoarse2, label="", color="lightgreen", marker="x")

            folders = key.split("/")
            ax.set_title("Fitted functions for %s" % (folders[1]))
            ax.set_xlabel("Simulation steps (normalized)")
            ax.set_ylabel("Distance")
            ax.grid(True)
            ax.set_xlim(0, 1.05)
            ax.set_ylim(0, 1.05)
            ax.legend(loc="upper left", bbox_to_anchor=(1,1))

            pdf.savefig(fig, bbox_inches='tight')


            # plot data examples
            fig, axs = plt.subplots(1, 11, figsize=(13, 1.3), dpi=200, sharey=True)
            fig.subplots_adjust(wspace=0.02, hspace=0.10)
            axs[0].set_ylabel("Data (z-mean)")
            fig.suptitle("%s - %s" % (folders[1], folders[2]))

            for i in range(data.shape[0]):
                ax = axs[i]
                ax.set_xticks([])
                ax.set_yticks([])
                ax.set_xlabel("$t=%d$" % i)

                sliced = data[i]

                mean = np.mean(sliced, axis=3)
                dMin = np.min(mean)
                dMax = np.max(mean)
                mean = (mean - dMin) / (dMax - dMin)
                ax.imshow(mean, vmin=0, vmax=1, interpolation="nearest")

            pdf.savefig(fig, bbox_inches='tight')

    pdf.close()
    print("Plot written to %s" % ("results/" + savePDF + ".pdf"))




