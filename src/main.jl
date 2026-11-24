# Brief: Julia script for decoding a hidden message in audio recording
#        It finds the start of the synchronization section (done twice)
#        Then it measures the phases of both carriers in each 10 ms symbol
#        Lastly, it converts the phases to characters using helper function
#        Output: the decoded message
# Author: Lukas Sofka
# Email: xsofkal00@stud.fit.vutbr.cz
# Last Edit: 23.11.2026
# Faculty of Information Technology, Brno University of Technology

# Packages used
using DSP, FFTW, Plots, Statistics, WAV

ENV["GKSwstype"] = "100"

# Graph Setting Variables
TICK_FONT_SIZE   = 14
GUIDE_FONT_SIZE  = 16
TITLE_FONT_SIZE  = 18
LEGEND_FONT_SIZE = 14
default(tickfontsize=TICK_FONT_SIZE, guidefontsize=GUIDE_FONT_SIZE, titlefontsize=TITLE_FONT_SIZE, legendfontsize=LEGEND_FONT_SIZE,
        colorbar_tickfontsize=TICK_FONT_SIZE, colorbar_titlefontsize=GUIDE_FONT_SIZE)

PATH = "xsofkal00.wav"
IMG_PATH = "./img/"

# Checks the existence of dir ./img
mkpath(IMG_PATH)

# End if audio file is missing
if !isfile(PATH)
    println("Missing audio file: " * PATH)
    exit(1)
end

# Approximation of the number of symbols (more than the message has, the rest is noise)
approx_symbols = 60
msg_len = 45

# Read the audio file from PATH
x, fs = wavread(PATH)
fs = Int(fs) # Transform the sample rate to Int
x = vec(x)
n_samples = length(x)
duration = n_samples / fs

# Durations in seconds
sync_duration   = 0.600  #s
symbol_duration = 0.010  #s

# Number of samples for sync and symbol
sync_samples_count   = Int(sync_duration * fs)
symbol_samples_count = Int(symbol_duration * fs)
part_len             = sync_samples_count ÷ 3


# == Exploring the signal ==
# Spectrogram of the whole 10s of signal
window_width = 800 # Window width, set to 800 samples
window_shift = 250 # Window shift to right, overlap is now 550 samples

# Computes the spectrogram and returns a structure with power, freq and time
S_full = spectrogram(x, window_width, window_width - window_shift, fs=fs, window=hanning)

# Converting to decibels => better for visualization
P_full = pow2db.(S_full.power)

# Drawing the heatmap of the spectrogram
# We set clims (color limits) for better contrast
spec_full_plot = heatmap(S_full.time, S_full.freq, P_full, clims=(maximum(P_full) - 40, maximum(P_full)), ylims = (0,4000),
                         xlabel="t [s]", ylabel="f [Hz]", colorbar_title="dB", title="Spectrogram, window = $(window_width) samples",
                         size=(1920, 1080), margin=15Plots.mm, xticks = 0:0.5:10)
savefig(spec_full_plot, IMG_PATH * "spectrogram.png")


# == Finding the starting index of synchronization ==
# Frequencies from the spectrogram (multiples of 100Hz)
# These constants are approximated from the spectrogram
freq_A = 800
freq_B = 1100
search_range = round(Int, 4.3fs) : round(Int, 4.7fs)

n = 0:part_len-1
reference_A = exp.(-1 * im * 2 * pi * freq_A * n / fs)
reference_B = exp.(-1 * im * 2 * pi * freq_B * n / fs)

# Finding the spot where the correlation will be the highest
correlation_scores = zeros(length(search_range))
for (k, s) in enumerate(search_range)
    window_1 = x[s : s + part_len - 1]
    window_2 = x[s + part_len : s + 2*part_len - 1]
    window_3 = x[s + 2*part_len : s + 3*part_len - 1]

    correlation_scores[k] = abs(sum(window_1 .* reference_A)) + abs(sum(window_2 .* reference_B)) + abs(sum(window_3 .* reference_A))
end

# Get the index from which to start
sync_start = search_range[argmax(correlation_scores)]
println("Start of sync at index: ", sync_start)


# == Refine the sync_start ==
# Helper functions for finding the avg distance to nearest allowed angle
nearest_step(ph) = round.(Int, ph ./ 60)
grid_error(ph) = mean(abs.(ph .- 60 .* nearest_step(ph)))

function symbol_phases(start)
    message_start = start + sync_samples_count
    ph = zeros(msg_len, 2)
    for i in 1:msg_len
        seg = x[message_start + (i-1)*symbol_samples_count : message_start + i*symbol_samples_count - 1]
        X = rfft(seg)
        ph[i, 1] = rad2deg(angle(X[9]))  # Freq 800Hz
        ph[i, 2] = rad2deg(angle(X[12])) # Freq 1100Hz
    end
    return ph
end

searched_window = 30
# Window of possible indices that may satisfy the phase condition
candidate_starts = sync_start-searched_window : sync_start+searched_window
errors = zeros(length(candidate_starts))
for (k, s) in enumerate(candidate_starts)
    ph = symbol_phases(s)
    errors[k] = grid_error(ph[:, 1]) + grid_error(ph[:, 2])
end

sync_start = candidate_starts[argmin(errors)]
println("Refined start of sync: ", sync_start)

savefig(plot(candidate_starts, errors, xlabel="candidate sync start [sample]", ylabel="grid error [°]",
             title="Average distance of the phases from valid positions", legend=false,
             size=(1600, 600), margin=10Plots.mm, xticks=first(candidate_starts):5:last(candidate_starts), minorticks=5),
             IMG_PATH * "candidates_errors.png")


# == Verifying correctness of our findings ==
# Windows where the frequencies will appear
part_ranges = [sync_start + (i-1)*part_len : sync_start + i*part_len - 1 for i in [1,2,3]]
f_part = rfftfreq(part_len, fs)

part1 = x[part_ranges[1]]
part2 = x[part_ranges[2]]
part3 = x[part_ranges[3]]

# Calculate DFT for these sections
X_part_1 = abs.(rfft(part1))
X_part_2 = abs.(rfft(part2))
X_part_3 = abs.(rfft(part3))

# Creating subplots
x_limit = (300, 2500)

# Prepare the plots
p1 = plot(f_part, X_part_1, title="Part 1: Samples: $(first(part_ranges[1])) - $(last(part_ranges[1]))",
          xlims = x_limit, xlabel="f [Hz]", ylabel="|X|", legend=false)

p2 = plot(f_part, X_part_2, title="Part 2: Samples: $(first(part_ranges[2])) - $(last(part_ranges[2]))",
          xlims = x_limit, xlabel="f [Hz]", ylabel="|X|", legend=false)

p3 = plot(f_part, X_part_3, title="Part 3: Samples: $(first(part_ranges[3])) - $(last(part_ranges[3]))",
          xlims = x_limit, xlabel="f [Hz]", ylabel="|X|", legend=false)

# Plot the graphs
savefig(plot(p1, p2, p3, layout=(3, 1), size=(1920, 1060), margin=10Plots.mm), IMG_PATH * "sync_spectra.png")

# Candidates are multiples of 100Hz
candidates = 200:100:8000
# Frequency resolution is equal to 5Hz
frequency_resolution = fs / part_len
sync_part_bins = [Int(h / frequency_resolution) + 1 for h in candidates]

# argmax returns the position within the candidates subset
# So if we want to get value on that index: X_part_1[sync_part_bins][idx1_sync_part_bins]
idx1_sync_part_bins = argmax(X_part_1[sync_part_bins])
idx2_sync_part_bins = argmax(X_part_2[sync_part_bins])
idx3_sync_part_bins = argmax(X_part_3[sync_part_bins])

println("Sync part 1 carrier: ", candidates[idx1_sync_part_bins], " Hz. Value: ", X_part_1[sync_part_bins][idx1_sync_part_bins])
println("Sync part 2 carrier: ", candidates[idx2_sync_part_bins], " Hz. Value: ", X_part_2[sync_part_bins][idx2_sync_part_bins])
println("Sync part 3 carrier: ", candidates[idx3_sync_part_bins], " Hz. Value: ", X_part_3[sync_part_bins][idx3_sync_part_bins])


# == Finding the symbols ==
# The sync has the pattern A, B, A -> the message uses only the two distinct frequencies
# unique returns the A and B
carriers = unique([candidates[idx1_sync_part_bins], candidates[idx2_sync_part_bins], candidates[idx3_sync_part_bins]])
println("Carriers: ", carriers, " Hz")

# Where the message begins
message_start = sync_start + sync_samples_count

# The samples of the message
message_samples = x[message_start : message_start + approx_symbols * symbol_samples_count - 1]

frequency_resolution_symbol = fs / symbol_samples_count
symbol_bins = [round(Int, freq / frequency_resolution_symbol) + 1 for freq in carriers]   # +1: bin 1 is 0 Hz

# Matrix of DFT values: one row per symbol, one column per carrier
C = zeros(ComplexF64, approx_symbols, length(carriers))

# We calculate DFT on each symbol window (160 samples)
for i in 1:approx_symbols
    symbol_samples = message_samples[(i-1)*symbol_samples_count + 1 : i * symbol_samples_count]
    C[i, :] = rfft(symbol_samples)[symbol_bins]
end

# Approximation of the end of the message with line graph
mags = abs.(C)
savefig(plot(mags, label=["$(carriers[1]) Hz" "$(carriers[2]) Hz"], xlabel="symbol index", ylabel="|X|", xticks = 0:5:60, minorticks = 5,
             title="Magnitude of the carriers in each symbol", size=(1600, 600), margin=10Plots.mm), IMG_PATH * "symbol_magnitudes.png")


# == Phases of the carriers ==
# Each number in the array is a complex number
# We take the angles from the complex numbers, and convert them to degrees
# Then we plot histogram to see that the angles should approximately land into the multiples of 60
phases = rad2deg.(angle.(C[1:msg_len, :]))

# Histogram of the phases of each carrier
hist_conf = (bins=-180:10:180, xlabel="phase [°]", ylabel="count", legend=false, xticks=-180:60:180)
h1 = histogram(phases[:, 1]; title="800 Hz",  hist_conf...)
h2 = histogram(phases[:, 2]; title="1100 Hz", hist_conf...)
savefig(plot(h1, h2, layout=(1, 2), size=(1600, 600), margin=10Plots.mm, grid = true), IMG_PATH * "phase_histograms.png")


# == Converting phases to digits ==
# We need to round the phases to nearest allowed digit (phase ./ 60)
# We have 6 allowed phases (defined in assignment) and each is 60° apart
# So first we convert the value < -180, 180> to < -3, 3>
# then we use mod which maps it to numbers from 0 to 5 (remainders of 6)

digits = mod.(nearest_step(phases), 6)
values = 6 .* digits[:, 1] + digits[:, 2]

# Helper function for transforming the values to characters
function value_to_char(value)
    if (value < 26)
        return Char('A' + value)
    elseif (value == 26)
        return ' '
    elseif (value == 27)
        return ','
    elseif (value == 28)
        return '.'
    elseif (value == 35)
        return '\n'
    else
        return "[$value]"
    end
end

# Final conversion
text = join([value_to_char(v) for v in values])
write("zprava.txt", text)
println("Message decoded: ", text)
