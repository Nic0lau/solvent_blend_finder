import math

import config

class Point:
        def __init__(self, name: str, dD: float, dP: float, dH: float):
                self.name = name
                self.dD = dD
                self.dP = dP
                self.dH = dH
class Polymer:
        def __init__(self, center: Point, radius: float):
                self.center = center
                self.radius = radius
class Blend:
        def __init__(self, solvents: tuple[Point], amounts: tuple[float]):
                self.solvents = solvents
                self.amounts = amounts
                dD = dP = dH = 0

                for i in range(len(self.solvents)):
                        dD += self.solvents[i].dD * self.amounts[i] / 100
                        dP += self.solvents[i].dP * self.amounts[i] / 100
                        dH += self.solvents[i].dH * self.amounts[i] / 100
                        
                self.point = Point("", dD, dP, dH)
        def calc_RED(self, polymer: Polymer) -> float:
                return math.sqrt((4 * (self.point.dD - polymer.center.dD)**2 +
                                  (self.point.dP - polymer.center.dP)**2 +
                                  (self.point.dH - polymer.center.dH)**2)) / polymer.radius
        def describe(self, max_amount: int) -> str:
                res = config.CSV_SEPARATOR.join(f"{self.solvents[i].name}"+config.CSV_SEPARATOR+f"{self.amounts[i]}" for i in range(len(self.solvents)))
                for i in range(max_amount - len(self.solvents)):
                    res += config.CSV_SEPARATOR * 2
                return res
class Blend_Score:
        def __init__(self, blend: Blend, score: float):
                self.blend = blend
                self.score = score 
                self.left = None
                self.right = None
class Blend_Score_Tree:
        def __init__(self):
                self.root = None
        def insert(self, node: Blend_Score):
                if self.root is None:
                        self.root = node
                        return
                current = self.root
                while True:
                        if node.score < current.score:
                                if current.left is None:
                                        current.left = node
                                        return
                                current = current.left
                        else:
                                if current.right is None:
                                        current.right = node
                                        return
                                current = current.right
        def traverse(self):
                def _traverse(node: Blend_Score):
                        if node:
                                yield from _traverse(node.left)
                                yield node
                                yield from _traverse(node.right)
                return tuple(_traverse(self.root))
        def get_leftmost(self):
                cur = self.root
                while cur and cur.left:
                        cur = cur.left
                return cur
