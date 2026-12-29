"""Export 600 dpi RGB TIFF files from standalone figure PDFs."""
from pathlib import Path
import fitz
from PIL import Image
D=Path(__file__).resolve().parent/'artwork'
for f in sorted(D.glob('Figure_*.pdf')):
    with fitz.open(f) as pdf:
        pix=pdf[0].get_pixmap(dpi=600,alpha=False,colorspace=fitz.csRGB)
        im=Image.frombytes('RGB',[pix.width,pix.height],pix.samples)
        im.save(f.with_suffix('.tif'),dpi=(600,600),compression='tiff_lzw')
