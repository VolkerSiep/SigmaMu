from pathlib import Path
from matplotlib import pyplot

style_file = Path(__file__).with_name("simu.mplstyle")
pyplot.style.use(style_file)
