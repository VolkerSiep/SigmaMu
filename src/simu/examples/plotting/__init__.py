from pathlib import Path
from matplotlib import pyplot

style_file = Path(__file__).with_name("simu.mplstyle")

print(f"Style file: {style_file}")
print(f"Exists: {style_file.exists()}")
print(f"Is file: {style_file.is_file()}")

pyplot.style.use(style_file)
