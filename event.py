"""Causal transient correction. Uses only measured line and voltage error."""
from collections import deque

class Event:
    def __init__(self):
        self.left=0
        self.pending=deque()
        self.events=[]
    def __call__(self,du,now,prior,e,old):
        self.left=max(0,self.left-1)
        shift=0.
        if abs(du)>.06:
            self.left=200
            self.pending.clear()
            if now is not None and prior is not None:
                a=(10*(now-prior)-du)/9
                # Sum = one. Temporarily overdrive current, then cancel the excess.
                self.pending.extend([.65*a,.55*a]+[0.]*10+[-.2*a])
                self.events.append('line')
        elif not self.left and abs(old)<.001 and abs(e-old)>.002:
            self.left=200
            di=max(-.9,min(.9,22*(e-old)/.54))
            self.pending.extend([.75*10*di/(9*8)]*8)
            shift=.65*.12*di/9
            self.events.append('load')
        return (self.pending.popleft() if self.pending else 0.),shift
