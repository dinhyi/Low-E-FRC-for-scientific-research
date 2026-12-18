from offset import generate
if __name__=='__main__':
    jobs=[(w,ps,d,ps) for w in (.21,.23,.25,.27,.29,.31,.33) for ps,d in ((.1,.015),(.1,-.12),(.1,-.32),(.1,-.45),(.15,.015),(.20,.015))]
    generate('R',jobs,'failed.csv','anchored.csv')
