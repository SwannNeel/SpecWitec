import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import imageio.v3 as iio
from pathlib import Path
from PyQt6 import QtWidgets
import pyqtgraph as pg
import sys

class Scan :
    def __init__(self, dataframe, shape, scanRange, intTime, grating, spectralCenter, unit, name):
        self.Dataframe= dataframe
        self.Shape = shape
        self.ScanRange = scanRange
        self.IntTime = intTime
        self.Grating = grating
        self.SpectralCenter = spectralCenter
        self.Unit = unit
        self.Name = name


class Spec :
    def __init__(self, df, unit, position):
        self.Dataframe = df
        self.U = unit
        self.P = position


def importScan(filename,ext): #ouvre spectres.txt et retourne le nombre de spectres et un array par spectre
    
    #Extract from spec.txt to panda dataframe
    spec = pd.read_csv(filename+ext, sep='\t')
    unit = spec.iloc[0,0]
    spec_inf = pd.read_csv(filename+' Information'+ext, sep=':\t', on_bad_lines='skip', encoding_errors='replace', engine='python')
    spec_inf = pd.Series(spec_inf[filename])

    #Extract informations from spec_Information.txt to the Scan Class
    n_lines = int(spec_inf.loc['Lines per Image'])
    n_ptsPerLine = int(spec_inf.loc['Points per Line'])
    shape = (n_lines, n_ptsPerLine)
    intTime = float(spec_inf.loc['Scan Speed [s/Line]'])/n_ptsPerLine
    spectralCenter = float(spec_inf.loc['Spectral Center [nm]'])
    grating = int(spec_inf.loc['Grating'][4:7])
    #[X,Y,Z,H,W]
    scanRange = [float(spec_inf.loc['Scan Origin X [�m]']), float(spec_inf.loc['Scan Origin Y [�m]']), float(spec_inf.loc['Scan Origin Z [�m]']), float(spec_inf.loc['Scan Height [�m]']), float(spec_inf.loc['Scan Width [�m]'])] 
    importedScan = Scan(spec.drop(0).astype(np.float64), shape, scanRange, intTime, grating, spectralCenter, unit, filename)
    return(importedScan)

def specFromScan(scan, Unit, point, line): #Extract one spectrum of the scan at the position (point/ligne)
    n_lines, n_ptsPerLine = scan.Shape
    if line < n_lines and point < n_ptsPerLine :
        col_name = scan.Name+'_Spec.Data 1_F('+str(point)+'/'+str(line)+')'
        spec_df = scan.Dataframe[['X-Axis', col_name]]
        spec_df.rename(columns={'X-Axis': Unit, col_name: 'I'}, inplace=True)

    else :
        print("Error : out of scan's range")
    
    if Unit != scan.Unit :
        spec_df=spec_df.apply(lambda x: convertUnit(x, unit=scan.Unit) if x.name == Unit else x)
    scanRange = scan.ScanRange
    position = [scanRange[0]+point*scanRange[4]/n_ptsPerLine, scanRange[1]+line*scanRange[3]/n_lines ]
    specfromscan = Spec(spec_df, Unit, position)
    return(specfromscan)

def specFromFile(filename):
    return()

def convertUnit(value, unit, laser_wl=532): #Convert nm <-> rel. 1/cm, unit variable needs to be the start unit
    if unit=='nm':
        return(1e7*((1/laser_wl)-1/value))
    if unit=='rel. 1/cm':
        return(1/((1/laser_wl)-(value/1e7)))



class RamanGUI(QtWidgets.QMainWindow):
    def __init__(self, scan):
        super().__init__()

        self.scan = scan
        self.n_lines, self.n_pts = scan.Shape

        self.setWindowTitle("Raman Scan Viewer")
        pg.setConfigOption('background', 'w')  # blanc
        pg.setConfigOption('foreground', 'k')  # texte noir
        # Widget central
        cw = QtWidgets.QWidget()
        self.setCentralWidget(cw)
        layout = QtWidgets.QVBoxLayout() 
        cw.setLayout(layout)

        #Bouton unit
        self.unit_button = QtWidgets.QPushButton("Switch to rel. 1/cm")
        layout.addWidget(self.unit_button)

        self.current_unit = self.scan.Unit  # 'nm' au départ

        # axes
        self.x_axis_cm = self.scan.Dataframe['X-Axis'].values
        self.x_axis_nm = convertUnit(self.x_axis_cm, unit='rel. 1/cm')

        self.x_axis = self.x_axis_cm  

        # connexion bouton
        self.unit_button.clicked.connect(self.toggle_unit)

        # Heatmap

        self.img = pg.ImageView()
        layout.addWidget(self.img)
        view = self.img.getView()  
        view.invertY(True)            

        # Spectrum
        self.spec_plot = pg.PlotWidget()
        self.spec_curve = self.spec_plot.plot(pen=pg.mkPen('b', width=2))  
        layout.addWidget(self.spec_plot)

        # Plage Filtre
        self.region = pg.LinearRegionItem()
        self.spec_plot.addItem(self.region)

        # Marqueur sur la heatmap
        self.marker = pg.ScatterPlotItem(size=8, brush='r')
        self.img.addItem(self.marker)

        # Cache des spectres
        self.spectra_cache = self.build_cache()

        # Axe spectral
        self.x_axis = self.scan.Dataframe['X-Axis'].values

        # Initialisation
        self.current_point = (0, 0)

        #région par défaut = tout le spectre
        self.region.setRegion([self.x_axis.min(), self.x_axis.max()])

        self.update_spectrum(0, 0)
        self.update_heatmap()

        # Events
        self.img.getView().scene().sigMouseClicked.connect(self.click_map)
        self.region.sigRegionChanged.connect(self.update_heatmap)

    def build_cache(self):
        """Stocke tous les spectres pour accès rapide"""
        cache = {}
        for y in range(self.n_lines):
            for x in range(self.n_pts):
                col = f"{self.scan.Name}_Spec.Data 1_F({x}/{y})"
                cache[(x, y)] = self.scan.Dataframe[col].to_numpy()
        return cache

    def update_spectrum(self, x, y):
        spec = self.spectra_cache[(x, y)]
        self.spec_curve.setData(self.x_axis, spec)
        self.spec_plot.setTitle(f"Spectrum ({x},{y})")
        self.spec_plot.setLabel('bottom', self.current_unit)
        # update marker
        self.marker.setData([x], [y])

    def update_heatmap(self):
        minX, maxX = self.region.getRegion()
        mask = (self.x_axis >= minX) & (self.x_axis <= maxX)

        img = np.zeros((self.n_lines, self.n_pts))

        for (x, y), spec in self.spectra_cache.items():
            img[y, x] = spec[mask].sum()

        self.img.setImage(img.T)

    def click_map(self, event):
        pos = event.scenePos()
        vb = self.img.getView()

        if vb.sceneBoundingRect().contains(pos):
            mousePoint = vb.mapSceneToView(pos)

            x = int(np.clip(round(mousePoint.x()), 0, self.n_pts - 1))
            y = int(np.clip(round(mousePoint.y()), 0, self.n_lines - 1))

            
            self.current_point = (x, y)
            self.update_spectrum(x, y)

    def toggle_unit(self):
        if self.current_unit == 'nm':
            self.current_unit = 'rel. 1/cm'
            self.x_axis = self.x_axis_cm
            self.unit_button.setText("Switch to nm")
        else:
            self.current_unit = 'nm'
            self.x_axis = self.x_axis_nm
            self.unit_button.setText("Switch to rel. 1/cm")

        self.update_spectrum(*self.current_point)

        minX, maxX = self.region.getRegion()
        new_min = convertUnit(minX, unit='nm') if self.current_unit == 'rel. 1/cm' else convertUnit(minX, unit='rel. 1/cm')
        new_max = convertUnit(maxX, unit='nm') if self.current_unit == 'rel. 1/cm' else convertUnit(maxX, unit='rel. 1/cm')

        self.region.setRegion([new_min, new_max])

        self.update_heatmap()

def launch_gui(scan):
    app = QtWidgets.QApplication(sys.argv)
    win = RamanGUI(scan)
    win.show()
    sys.exit(app.exec())

Scan = importScan('nanowire-scan_002', '.txt')
launch_gui(Scan)


#openFile('Raman-Sic_1603.txt')
#openFile_v2('Raman-Sic_1603.txt')

#Scan = importScan('nanowire-scan_002','.txt')
#Spec = specFromScan(Scan, 'nm', 48, 4)
#print(Scan.Dataframe)
#print(Spec.Dataframe)
#print(Spec.P)
#Spec.Dataframe.plot.line(x='nm', y='I')
#plt.show()
