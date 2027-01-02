"""Numerical retry policy for Axis8 R1, time measured in integer picoseconds."""
def ticks(t):
    return int(round(t*1e12))

class Exhausted(RuntimeError):pass

class Guard:
    def __init__(self, minimum, path, load, save, fingerprint):
        self.lo=ticks(minimum)
        self.path=path
        self.store=save
        self.fingerprint=fingerprint
        self.until=self.cap=self.failures=0
        if path.exists():
            d=load(path)
            if d['stamp']!=fingerprint:raise ValueError('Retry version mismatch')
            self.until,self.cap,self.failures=(d[k] for k in ('end_ps','max_dt_ps','rejects'))

    def persist(self,reason):
        self.store(self.path,dict(stamp=self.fingerprint,end_ps=self.until,max_dt_ps=self.cap,
                                  rejects=self.failures,last_reason=reason))
    def dt(self,current,proposed):
        if self.cap and ticks(current)<self.until:
            return min(ticks(proposed),self.cap)*1e-12
        return proposed
    def committed(self,current):
        # Reset a retry ceiling only after publishing a verified recovery pair.
        if self.cap and ticks(current)>=self.until:
            self.until=self.cap=self.failures=0
            self.persist('recovered')
    def reject(self,now,trial,exc):
        t=ticks(now);dt=ticks(trial)
        if t>=self.until:self.failures=0
        self.failures+=1
        self.until=max(self.until,t+dt)
        self.cap=max(self.lo,dt//2)
        self.persist(str(exc))
        if dt<=self.lo or self.failures>12:
            raise Exhausted('Rejected at minimum dt or retry budget exhausted; the accepted checkpoint is unchanged') from exc
        return self.cap*1.e-12
