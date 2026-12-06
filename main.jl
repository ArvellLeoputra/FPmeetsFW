# Load FPmeetsFW as the active-project package
using FPmeetsFW

fileName, config, resultsDir = loadConfig(ARGS)
runInstance(fileName, config, resultsDir)
