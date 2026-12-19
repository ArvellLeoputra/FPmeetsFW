# Run the instance twice and keep only the second run, so its times do not include Julia's compilation.
using FPmeetsFW

fileName, config, resultsDir = loadConfig(ARGS)
instanceName = basename(fileName)

# Warm-up run, output and results are discarded
println("Warming up on $instanceName...")
redirect_stdout(devnull) do
    runInstance(fileName, config, "")
end

# Measured run
println("Running $instanceName...")
runInstance(fileName, config, resultsDir)
