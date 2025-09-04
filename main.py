import sys
import numpy as np
from Bio import SeqIO
from scipy.signal import find_peaks
import matplotlib.pyplot as plt
from matplotlib.backends.backend_qt5agg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.backends.backend_qt5agg import NavigationToolbar2QT as NavigationToolbar
from PyQt5.QtWidgets import (
    QApplication,
    QVBoxLayout,
    QWidget,
    QFileDialog,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QLabel,
    QHBoxLayout,
    QLineEdit,
    QMessageBox,
    QSlider,
    QMenu,
    QInputDialog
)
from PyQt5.QtCore import Qt, pyqtSignal

def read_ab1_file(file_path):
    record = SeqIO.read(file_path, "abi")
    channels = ['DATA9', 'DATA10', 'DATA11', 'DATA12']
    traces = {}
    for channel in channels:
        traces[channel] = np.array(record.annotations['abif_raw'][channel])
    return traces

def analyze_highest_intensity(traces, min_distance=2, prominence=0.04, min_height=50):
    data = {
        'G': traces['DATA9'],
        'A': traces['DATA10'],
        'T': traces['DATA11'],
        'C': traces['DATA12']
    }

    peak_intensities = {base: [] for base in data.keys()}
    peak_positions = {base: [] for base in data.keys()}

    for base, intensities in data.items():
        peaks, properties = find_peaks(
            intensities,
            distance=min_distance,
            prominence=prominence,
            height=min_height
        )
        peak_intensities[base] = intensities[peaks].tolist()
        peak_positions[base] = peaks.tolist()

    return peak_intensities, peak_positions

def custom_peak_evaluation(traces, peak_positions, peak_intensities, min_distance=3):
    all_peaks = []
    bases = ['G', 'A', 'T', 'C']

    for base in bases:
        for pos, intensity in zip(peak_positions[base], peak_intensities[base]):
            all_peaks.append((pos, base, intensity))

    peaks_after_cross_base_filter = []
    for pos, base, intensity in all_peaks:
        higher_signal_exists = False
        for other_base in bases:
            if other_base == base:
                continue
            other_channel = f'DATA{9 + bases.index(other_base)}'
            if traces[other_channel][pos] > intensity:
                higher_signal_exists = True
                break
        if not higher_signal_exists:
            peaks_after_cross_base_filter.append((pos, base, intensity))

    sorted_peaks = sorted(peaks_after_cross_base_filter, key=lambda x: x[2], reverse=True)

    filtered_peaks = []
    selected_positions = []

    for pos, base, intensity in sorted_peaks:
        if not any(abs(pos - selected_pos) <= min_distance for selected_pos in selected_positions):
            filtered_peaks.append((pos, base, intensity))
            selected_positions.append(pos)

    filtered_peaks.sort(key=lambda x: x[0])

    return filtered_peaks

def extract_sequence_from_peaks(filtered_peaks, start_pos=0, end_pos=None, overlap=0):
    if end_pos is None:
        end_pos = max(pos for pos, _, _ in filtered_peaks) if filtered_peaks else 0
    relevant_peaks = [
        peak for peak in filtered_peaks
        if start_pos <= peak[0] <= end_pos
    ]
    relevant_peaks.sort(key=lambda x: x[0])

    sequence = []
    current_pos = start_pos - 1

    for pos, base, _ in relevant_peaks:
        if pos >= current_pos + overlap:
            sequence.append((pos, base))
            current_pos = pos
    return sequence, pos if sequence else start_pos

class ScrollableSequenceWidget(QWidget):
    sequenceEdited = pyqtSignal(list)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.layout = QHBoxLayout(self)
        self.table = QTableWidget(2, 0, self)
        self.table.horizontalHeader().setVisible(False)
        self.table.verticalHeader().setVisible(False)
        self.table.setVerticalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self.table.setContextMenuPolicy(Qt.CustomContextMenu)
        self.table.customContextMenuRequested.connect(self.open_context_menu)
        self.table.cellDoubleClicked.connect(self.handle_double_click)
        self.layout.addWidget(self.table)
        self.setLayout(self.layout)
        self.manual_edits = {}  # Store manual edits: {column: (position, base)}

    def open_context_menu(self, pos):
        context_menu = QMenu(self)
        add_base_action = context_menu.addAction("Add Base")
        delete_base_action = context_menu.addAction("Delete Base")
        action = context_menu.exec_(self.mapToGlobal(pos))

        if action == add_base_action:
            self.add_base(pos)
        elif action == delete_base_action:
            self.delete_base(pos)
    
    def delete_base(self, pos):
        col = self.table.columnAt(pos.x())
        if col >= 0:
            sequence = self.get_current_sequence()
            try:
                del sequence[col]
                self.set_sequence(sequence)
                self.emit_sequence()
            except IndexError:
                pass

    def add_base(self, pos):
        col = self.table.columnAt(pos.x())
        if col < 0:
            col = self.table.columnCount()

        base, ok = QInputDialog.getText(self, "Add Base", "Enter Base (G, A, T, C, N):")
        if ok and base.upper() in ["G", "A", "T", "C", "N"]:
            sequence = self.get_current_sequence()
            if sequence:
                if col < len(sequence):
                    new_pos = sequence[col][0] + 1
                else:
                    new_pos = sequence[-1][0] + 1 if sequence else 0       
            else:
                new_pos = 0
            sequence.insert(col+1, (new_pos, base.upper()))
            self.set_sequence(sequence)
            self.emit_sequence()

    def handle_double_click(self, row, col):
        if row == 1:
            current_base = self.table.item(row, col).text()
            base, ok = QInputDialog.getText(self, "Edit Base", "Enter Base (G, A, T, C, N):", text=current_base)
            if ok and base.upper() in ["G", "A", "T", "C", "N"]:
                pos_item = self.table.item(0, col)
                pos = int(pos_item.text()) if pos_item else 0
                self.manual_edits[col] = (pos, base.upper())
                self.update_table_with_edits()
                self.emit_sequence()
        elif row == 0:
            current_pos = self.table.item(row, col).text()
            pos, ok = QInputDialog.getInt(self, "Edit Position", "Enter Position:", int(current_pos))
            if ok:
                base_item = self.table.item(1, col)
                base = base_item.text() if base_item else 'N'
                self.manual_edits[col] = (pos, base)
                self.update_table_with_edits()
                self.emit_sequence()

    def update_table_with_edits(self):
        sequence = self.get_current_sequence()
        self.set_sequence(sequence)

    def get_current_sequence(self):
        sequence = []
        for col in range(self.table.columnCount()):
            pos_item = self.table.item(0, col)
            base_item = self.table.item(1, col)
            if pos_item and base_item:
                pos = int(pos_item.text())
                base = base_item.text()
                sequence.append((pos, base))
        return sequence

    def emit_sequence(self):
        current_sequence = self.get_current_sequence()
        self.sequenceEdited.emit(current_sequence)

    def set_sequence(self, sequence):
        self.table.setRowCount(2)
        self.table.setColumnCount(len(sequence))
        for col, (pos, base) in enumerate(sequence):
            pos_item = QTableWidgetItem(str(pos))
            base_item = QTableWidgetItem(base)
            self.table.setItem(0, col, pos_item)
            self.table.setItem(1, col, base_item)
        self.table.resizeColumnsToContents()

class CustomNavigationToolbar(NavigationToolbar):
    def __init__(self, canvas, parent):
        super().__init__(canvas, parent)
        self.removeActions(['Zoom', 'Pan'])

    def removeActions(self, tooltips):
        for action in self.actions():
            if action.toolTip() and action.toolTip().strip().lower() in [tooltip.lower() for tooltip in tooltips]:
                self.removeAction(action)

class ChromatogramApp(QWidget):
    def __init__(self):
        super().__init__()
        self.total_bases = 0
        self.traces = None
        self.master_sequence = []
        self.start_pos = 0
        self.end_pos = 7000
        self.initUI()
        self.updating_scroll = False

    def initUI(self):
        self.layout = QVBoxLayout()
        self.input_sizer = QHBoxLayout()

        self.load_button = QPushButton('Load .ab1 File', self)
        self.load_button.clicked.connect(self.load_ab1_file)
        self.input_sizer.addWidget(self.load_button)
        self.start_label = QLabel("Start Position:", self)
        self.input_sizer.addWidget(self.start_label)
        self.start_input = QLineEdit(self)
        self.start_input.setText("0")
        self.input_sizer.addWidget(self.start_input)
        self.end_label = QLabel("End Position:", self)
        self.input_sizer.addWidget(self.end_label)
        self.end_input = QLineEdit(self)
        self.end_input.setText("7000")
        self.input_sizer.addWidget(self.end_input)
        self.save_button = QPushButton('Save Sequence', self)
        self.save_button.clicked.connect(self.save_sequence)
        self.input_sizer.addWidget(self.save_button)
        self.layout.addLayout(self.input_sizer)

        self.sequence_label = QLabel("Extracted Sequence:", self)
        self.layout.addWidget(self.sequence_label)
        self.sequence_widget = ScrollableSequenceWidget(self)
        self.sequence_widget.sequenceEdited.connect(self.update_master_sequence)
        self.layout.addWidget(self.sequence_widget)

        self.figure = plt.figure()
        self.canvas = FigureCanvas(self.figure)
        self.toolbar = CustomNavigationToolbar(self.canvas, self)
        self.layout.addWidget(self.toolbar)
        self.layout.addWidget(self.canvas)

        self.start_input.editingFinished.connect(self.on_position_changed)
        self.end_input.editingFinished.connect(self.on_position_changed)

        self.setLayout(self.layout)
        self.setWindowTitle('DNA Chromatogram Viewer')
        self.setGeometry(200, 200, 1200, 800)

    def load_ab1_file(self):
        options = QFileDialog.Options()
        file_path, _ = QFileDialog.getOpenFileName(
            self, "Open AB1 File", "", "AB1 Files (*.ab1);;All Files (*)", options=options
        )
        if file_path:
            try:
                self.traces = read_ab1_file(file_path)
                self.total_bases = len(self.traces['DATA9'])
                self.process_traces()
                self.plot_chromatogram()
            except Exception as e:
                QMessageBox.critical(self, "Error", f"Failed to load file:\n{str(e)}")

    def process_traces(self):
        peak_intensities, peak_positions = analyze_highest_intensity(
            self.traces, min_distance=2, prominence=0.04, min_height=50
        )
        self.filtered_peaks = custom_peak_evaluation(
            self.traces, peak_positions, peak_intensities, min_distance=3
        )
        self.master_sequence = [(pos, base) for (pos, base, _) in self.filtered_peaks]
        self.update_view_range()

    def update_view_range(self):
        try:
            self.start_pos = max(0, min(int(self.start_input.text()), self.total_bases - 1))
            self.end_pos = min(max(self.start_pos + 1, int(self.end_input.text())), self.total_bases)
        except ValueError:
            self.start_pos = 0
            self.end_pos = min(7000, self.end_pos)

        relevant_sequence = [
            (pos, base) for pos, base in self.master_sequence
            if self.start_pos <= pos <= self.end_pos
        ]
        relevant_sequence.sort(key=lambda x: x[0])
        if relevant_sequence:
            self.last_pos = relevant_sequence[-1][0]
        else:
            self.last_pos = self.end_pos
        self.sequence_widget.set_sequence(relevant_sequence)

        self.window_size = self.end_pos - self.start_pos
        scrollbar = self.sequence_widget.table.horizontalScrollBar()
        max_scroll = max(0, len(relevant_sequence) - self.window_size)
        scrollbar.setMinimum(0)
        scrollbar.setMaximum(max_scroll)
        scrollbar.setSingleStep(1)
        scrollbar.setPageStep(min(self.window_size, len(relevant_sequence)))

    def plot_chromatogram(self):
        if not hasattr(self, 'traces'):
            return

        self.figure.clf()
        self.ax = self.figure.add_subplot(111)
        colors = {'G': 'blue', 'A': 'red', 'T': 'green', 'C': 'black'}
        labels = {'DATA9': 'G', 'DATA10': 'A', 'DATA11': 'T', 'DATA12': 'C'}

        for channel, trace in self.traces.items():
            sliced_trace = trace[self.start_pos:self.end_pos]
            positions = range(self.start_pos, self.end_pos)
            self.ax.plot(positions, sliced_trace, label=labels[channel], color=colors[labels[channel]], linewidth=1)

        plotted_peaks = set()
        for pos, base in self.master_sequence:
            if self.start_pos <= pos < self.end_pos:
                channel = {'G': 'DATA9', 'A': 'DATA10', 'T': 'DATA11', 'C': 'DATA12'}.get(base, 'DATA9')
                if channel in self.traces:
                    intensity = self.traces[channel][pos]
                    self.ax.plot(pos, intensity, 'o', color=colors.get(base, 'gray'), markersize=4)
                    if (base, 'Peak') not in plotted_peaks:
                        self.ax.plot([], [], 'o', color=colors.get(base, 'gray'), label=f'{base} Peak')
                        plotted_peaks.add((base, 'Peak'))

        self.ax.set_title("DNA Sequencing Chromatogram")
        self.ax.set_xlabel("Base Position")
        self.ax.set_ylabel("Signal Intensity")
        self.ax.legend(loc='upper right', fontsize='small')
        self.ax.grid(True)
        self.ax.set_xlim(self.start_pos, self.last_pos+20)
        self.figure.tight_layout()
        self.canvas.draw()

    def on_position_changed(self):
        if not hasattr(self, 'traces'):
            QMessageBox.warning(self, "No File Loaded", "Please load an .ab1 file first.")
            return
        try:
            start = int(self.start_input.text())
            end = int(self.end_input.text())
            if start >= end:
                QMessageBox.warning(self, "Invalid Input", "Start Position must be less than End Position.")
                return
            if start < 0 or end > self.total_bases:
                QMessageBox.warning(self, "Invalid Input", f"Positions must be between 0 and {self.total_bases}.")
                return
        except ValueError:
            QMessageBox.warning(self, "Invalid Input", "Please enter valid integer values for positions.")
            return

        self.start_pos = start
        self.end_pos = end
        self.update_view_range()
        self.plot_chromatogram()

    def update_master_sequence(self, edited_sequence):
        new_master = [
            (pos, base) for pos, base in self.master_sequence
            if not (self.start_pos <= pos <= self.end_pos)
        ]
        new_master.extend(edited_sequence)
        pos_dict = {}
        for pos, base in new_master:
            pos_dict[pos] = base
        self.master_sequence = sorted(pos_dict.items(), key=lambda x: x[0])
        self.plot_chromatogram()

    def save_sequence(self):
        if hasattr(self, 'master_sequence'):
            filtered_sequence = [
                base for pos, base in self.master_sequence
                if self.start_pos <= pos <= self.end_pos
            ]
            sequence_str = ''.join(filtered_sequence)
            options = QFileDialog.Options()
            file_path, _ = QFileDialog.getSaveFileName(
                self, "Save Sequence", "", "Text Files (*.txt);;All Files (*)", options=options
            )
            if file_path:
                try:
                    with open(file_path, 'w') as f:
                        f.write(sequence_str)
                except Exception as e:
                    QMessageBox.critical(self, "Error", f"Failed to save sequence:\n{str(e)}")
        else:
            QMessageBox.warning(self, "No Sequence", "No sequence extracted to save.")

if __name__ == '__main__':
    app = QApplication(sys.argv)
    window = ChromatogramApp()
    window.show()
    sys.exit(app.exec_())