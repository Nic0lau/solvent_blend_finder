import config
import hsp

def read_polymers(file: str) -> hsp.Polymer:
        with open(file, 'r') as f:
                f.readline() # Skipping CSV header
                for line in f:
                        tokens = line.removesuffix('\n').split(config.CSV_SEPARATOR)
                        yield hsp.Polymer(hsp.Point(tokens[0], float(tokens[1]), float(tokens[2]), float(tokens[3])), float(tokens[4]))
def read_solvents(file: str) -> hsp.Point:
        with open(file, 'r') as f:
                f.readline() # Skipping CSV header
                for line in f:
                        tokens = line.removesuffix('\n').split(config.CSV_SEPARATOR)
                        yield hsp.Point(tokens[0], float(tokens[1]), float(tokens[2]), float(tokens[3]))
def read_blend_score(file: str) -> hsp.Blend_Score:
        with open(file, 'r') as f:
                solvents = []
                amounts = []
                f.readline() # Skipping CSV header
                tokens = tuple(filter(lambda x: x != '', f.readline().removesuffix('\n').split(config.CSV_SEPARATOR)))
                for i in range(len(tokens) - 3):
                        if i % 2 == 0:
                                solvents.append(hsp.Point(tokens[i], 0, 0, 0))
                        else:
                                amounts.append(float(tokens[i]))
                b = hsp.Blend(solvents, amounts)
                b.point.dD = float(tokens[-3])
                b.point.dP = float(tokens[-2])
                b.point.dH = float(tokens[-1])
                return hsp.Blend_Score(b, 0)

