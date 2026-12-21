from pathlib import Path
import matplotlib.pyplot as plt

style_file = Path(__file__).with_name("simu.mplstyle")
plt.style.use(style_file)
