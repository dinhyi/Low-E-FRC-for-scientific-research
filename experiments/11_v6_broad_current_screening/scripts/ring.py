from offset import generate
if __name__=='__main__':
    jobs=[(w,ps,d,ps,h) for w in (.23,.26,.29) for ps,d in ((.1,.015),(.1,-.22),(.15,.015)) for h in (.18,.33,.48)]
    generate('L',jobs,'ring_failed.csv','ring.csv')
