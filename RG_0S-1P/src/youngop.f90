!Module youngop interprets the symbolic expression of the Young
!operator (the permutational symmetry projector) that the user gives
!in the SYMMETRY line of an input/output file or of a wave-function
!file. It translates that expression into the EXPANDED FORM, which is
!the only form the rest of the program works with.
!
!This file is identical in all ECGPACK codes. It uses no other module
!and no MPI, so it can be tested on its own (see
!doc/devnotes/youngop). A change made here must be copied to every
!code.
!
!
!What the user may write
!-----------------------
!
!Blanks may be used anywhere; they are ignored. The expression is one
!of the following.
!
! 1. A sum of terms with no round brackets at all, for example
!
!        1          1+P23          P23*P45-1          S23*A245
!
! 2. A product of factors, at least one of which is a sum enclosed in
!    round brackets, for example
!
!        (1+P23)(1-P24)       2*(1+P23)       (1+P13P24)*(1+P34)*S12
!
!    Round brackets cannot be nested. Whatever stands outside the round
!    brackets must be a product (it cannot contain a sum).
!
! 3. One of the keywords  atom-singlet, atom-doublet, ..., atom-nonet
!    with nothing else. It means that particle 1 is a nucleus and all
!    other particles are electrons in a state of that multiplicity;
!    atom-triplet is the same as triplet_{2:N}, where N is the total
!    number of particles. An underscore may be used in place of the
!    hyphen (atom_triplet). These keywords can be disabled by the
!    caller (the PG codes, where particles 1 and 2 are the heavy ones,
!    do it).
!
!A term is an optional positive integer coefficient followed by any
!number of permutations and shorthand constructs. A multiplication
!sign, *, may be put between any two of these; it may also be left
!out.
!
!A permutation (transposition) of particles i and j is written as
!
!        Pij          where i and j are single digits 1...9, or
!        P_{i,j}      where i and j are any particle numbers.
!
!The shorthand constructs are
!
!        Sijk...      symmetrizer over particles i,j,k,... (single
!                     digits)
!        Aijk...      antisymmetrizer over the same
!        S_{set}      symmetrizer over a set of particles
!        A_{set}      antisymmetrizer over a set of particles
!        singlet_{set}, doublet_{set}, triplet_{set}, quartet_{set},
!        quintet_{set}, sextet_{set}, septet_{set}, octet_{set},
!        nonet_{set}  Young operator of identical spin-1/2 particles
!                     in a state of the given multiplicity
!
!where a set is a list of particle numbers and ranges separated by
!commas, for example {5,3,12}, {2:4} (particles 2, 3, and 4), or
!{2,3,7:9}. A particle may appear in a set only once.
!
!A shorthand construct is a product of factors in itself. It can
!therefore be multiplied by anything, but it cannot be added to or
!subtracted from anything: S23*A245, (S23)(A245), and 2*S23*(1+P45)
!are fine, while (1+S23) is an error.
!
!
!How the shorthand constructs are expanded
!-----------------------------------------
!
!For a set of particles a1,a2,...,ak (in the order they are listed)
!
!   S = (1+P[a1,a2]) (1+P[a1,a3]+P[a2,a3]) ... (1+P[a1,ak]+...+P[ak-1,ak])
!
!   A = (1-P[a1,a2]) (1-P[a1,a3]-P[a2,a3]) ... (1-P[a1,ak]-...-P[ak-1,ak])
!
!For a state of multiplicity M of k particles the Young tableau has
!two columns. Its rows of length two are the np=(k-M+1)/2 consecutive
!pairs (a1,a2),(a3,a4),...; each of the remaining M-1 particles forms
!a row of length one. The Young operator is the product of the
!symmetrizers over the rows followed by the antisymmetrizers over the
!first and over the second column:
!
!   (1+P[a1,a2]) (1+P[a3,a4]) ... * A_{a1,a3,...,unpaired} * A_{a2,a4,...}
!
!This is what utilities/input_file_manipulation/
!ecgpack_input_file_generator.py produces with its default order of
!the symmetrizers and antisymmetrizers. For example,
!
!   doublet_{2:6} = (1+P23)(1+P45)(1-P24)(1-P26-P46)(1-P35)
!
!
!The expanded form
!-----------------
!
!The expanded form is a string that holds a product of factors, every
!one of them enclosed in round brackets, with no blanks and no
!multiplication signs:
!
!        (1+P23)(1-P24)(1-P25-P45)
!
!A factor is a sum of terms. A term is an optional sign, an optional
!integer coefficient, and any number of permutations. In the expanded
!form every permutation takes exactly three characters, Pxy, where
!each of x and y is ONE character that stands for a particle number:
!'1',...,'9' for particles 1 through 9, and 'a','b',...,'z' for
!particles 10 through 35. Thus P_{5,12} becomes P5c. Functions
!YoungOpLabelToIndex and YoungOpIndexToLabel convert between the
!character and the number. For an expression that has only single-digit
!labels and whose factors are all enclosed in round brackets the
!expanded form is the expression itself with the blanks and the
!multiplication signs removed.
!
!The length of the expanded form is always smaller than the length of
!the string that receives it, so that at least one blank follows it.
!
!
!Errors
!------
!
!The routines of this module do not stop the program. They return a
!message (blank if there is no error) that begins with the error code:
!
!   EC0115  wrong symbol or wrong syntax
!   EC0116  wrong use of round brackets
!   EC0117  wrong particle label
!   EC0118  wrong use of a multiplicity keyword
!   EC0119  the line or the expanded form of the operator is too long
!
!The caller prints the message, for example with YoungOpPrintMsg, and
!stops the program.

module youngop
  implicit none
  private
  public :: YoungOpSplitLine,YoungOpExpand,YoungOpToText,YoungOpPrintMsg
  public :: YoungOpLabelToIndex,YoungOpIndexToLabel

!YoungOpErrMsgLen is the length that a caller should give to the
!string that receives an error message
  integer, parameter, public :: YoungOpErrMsgLen=511

!YoungOpMaxLabel is the largest particle number that can be denoted
!by a single character in the expanded form of the Young operator
  integer, parameter, public :: YoungOpMaxLabel=35

!LabelChars(i+1:i+1) is the character that denotes particle i in the
!expanded form of the Young operator
  character(36), parameter :: LabelChars='0123456789abcdefghijklmnopqrstuvwxyz'

!Names of the multiplicities; MultNames(M) is the name of 2S+1=M
  integer, parameter :: NumMultNames=9
  character(7), parameter :: MultNames(NumMultNames)=(/ &
    'singlet','doublet','triplet','quartet','quintet', &
    'sextet ','septet ','octet  ','nonet  ' /)

!The largest number of digits in a coefficient of the Young operator
  integer, parameter :: MaxCoeffDigits=9

contains

  function YoungOpIndexToLabel(Indx) result(Label)
!Function YoungOpIndexToLabel returns the character that denotes
!particle number Indx in the expanded form of the Young operator.
!Zero is allowed as well (it is denoted by '0'): some routines
!renumber the particles so that the count starts from zero. If Indx
!is not in the range 0...YoungOpMaxLabel the result is '?'.
    integer, intent(in) :: Indx
    character(1)        :: Label

    if ((Indx>=0).and.(Indx<=YoungOpMaxLabel)) then
      Label=LabelChars(Indx+1:Indx+1)
    else
      Label='?'
    endif

  end function YoungOpIndexToLabel


  function YoungOpLabelToIndex(Label) result(Indx)
!Function YoungOpLabelToIndex returns the particle number that
!character Label denotes in the expanded form of the Young operator.
!If the character does not denote any particle the result is -1.
    character(1), intent(in) :: Label
    integer                  :: Indx

    Indx=index(LabelChars,Label)-1

  end function YoungOpLabelToIndex


  subroutine YoungOpSplitLine(Line,Label,YString,ErrMsg)
!Subroutine YoungOpSplitLine splits the SYMMETRY line of a file,
!which was read as a whole into string Line, into the label (the first
!item of the line; the caller checks that it is SYMMETRY) and the
!expression of the Young operator, YString, which is everything that
!follows the label. The leading and trailing blanks of the expression
!are removed; otherwise it is returned exactly as it is in the line, so
!that the program can later write it to a file in the form the user
!gave it. Tabulation and carriage return symbols are replaced with
!blanks. ErrMsg is blank on success.
!
!The line has to be read as a whole (format '(a)'), not with a
!list-directed read: the commas and the blanks that the expression may
!contain would end a list-directed read prematurely.
    character(*), intent(in)  :: Line
    character(*), intent(out) :: Label,YString,ErrMsg
    integer i,j,k,n
    character(1) c

    Label=' '
    YString=' '
    ErrMsg=' '

    n=0
    do i=1,len(Line)
      if (.not.IsBlank(Line(i:i))) n=i
    enddo
    if ((n==len(Line)).and.(n>0)) then
      ErrMsg='Error EC0119 in YoungOpSplitLine: the SYMMETRY line is too long. '// &
        'A line of the header cannot have more than '//trim(IntToStr(len(Line)-1))// &
        ' characters (parameter Glob_IOFileHeadMaxStrLen in module globvars)'
      return
    endif

    !The label
    i=1
    do while (i<=n)
      if (.not.IsBlank(Line(i:i))) exit
      i=i+1
    enddo
    j=i
    do while (j<=n)
      if (IsBlank(Line(j:j))) exit
      j=j+1
    enddo
    if (j>i) Label=Line(i:j-1)

    !The expression of the Young operator
    i=j
    do while (i<=n)
      if (.not.IsBlank(Line(i:i))) exit
      i=i+1
    enddo
    if (i>n) then
      ErrMsg='Error EC0115 in YoungOpSplitLine: there is no expression of the '// &
        'Young operator in the SYMMETRY line'
      return
    endif
    if (n-i+1>len(YString)) then
      ErrMsg='Error EC0119 in YoungOpSplitLine: the expression of the Young operator '// &
        'is too long. It cannot have more than '//trim(IntToStr(len(YString)))// &
        ' characters (parameter Glob_YOperatorStrLen in module globvars)'
      return
    endif
    k=0
    do j=i,n
      k=k+1
      c=Line(j:j)
      if (IsBlank(c)) c=' '
      YString(k:k)=c
    enddo

  end subroutine YoungOpSplitLine


  subroutine YoungOpExpand(YString,NumParticles,AtomKeywords,YExpanded,Shorthand,ErrMsg)
!Subroutine YoungOpExpand checks the expression of the Young operator
!given by the user, YString, and translates it into the expanded form,
!YExpanded. Both forms are described at the beginning of this file.
!Arguments:
!  YString      :: (in) The expression of the Young operator as it
!                  is given in the SYMMETRY line.
!  NumParticles :: (in) The total number of particles in the system.
!                  A particle label must be in the range
!                  1...NumParticles.
!  AtomKeywords :: (in) If .false. the keywords atom-singlet,
!                  atom-doublet, etc. are rejected with an error
!                  message. It is set to .false. by the codes in which
!                  particle 1 is not the only particle that differs
!                  from the others (PG_0S and PG_1P).
!  YExpanded    :: (out) The expanded form of the Young operator. It
!                  is blank if there is an error.
!  Shorthand    :: (out) .true. if the expression contains
!                  symmetrizers, antisymmetrizers, or multiplicity
!                  keywords, which this subroutine has replaced with
!                  their expansions.
!  ErrMsg       :: (out) Blank if there is no error. Otherwise an
!                  error message that begins with the error code.
!                  Its length should be YoungOpErrMsgLen.
    character(*), intent(in)  :: YString
    integer, intent(in)       :: NumParticles
    logical, intent(in)       :: AtomKeywords
    character(*), intent(out) :: YExpanded
    logical, intent(out)      :: Shorthand
    character(*), intent(out) :: ErrMsg
!Local variables:
!W(1:n) is the expression with all blanks removed. T(1:lt) collects the
!text of the factor that is being read. The expanded form is
!accumulated in YExpanded(1:OutLen).
    character(len(YString))   :: W
    character(len(YExpanded)) :: T
    integer n,lt,OutLen
    integer i,j,k,m,NumFactors
    logical AfterStar
    character(1) c
    integer Set(YoungOpMaxLabel),SetSize

    YExpanded=' '
    Shorthand=.false.
    ErrMsg=' '
    OutLen=0
    lt=0
    T=' '

    if ((NumParticles<1).or.(NumParticles>YoungOpMaxLabel)) then
      call Fail('EC0117','the number of particles ('//trim(IntToStr(NumParticles))// &
        ') is not in the range 1...'//trim(IntToStr(YoungOpMaxLabel))// &
        ' that the Young operator routines support')
      return
    endif

    !Remove all blanks
    W=' '
    n=0
    do i=1,len(YString)
      c=YString(i:i)
      if (IsBlank(c)) cycle
      n=n+1
      W(n:n)=c
    enddo
    if (n==0) then
      call Fail('EC0115','the expression of the Young operator is empty')
      return
    endif

    !Check that there are no symbols that can never appear
    do i=1,n
      c=W(i:i)
      if (IsDigit(c).or.IsLower(c)) cycle
      if (index('PSA+-*()_{},:',c)>0) cycle
      if (index('BCDEFGHIJKLMNOQRTUVWXYZ',c)>0) then
        call Fail('EC0115','the Young operator contains symbol "'//c// &
          '", which is not allowed. The only capital letters that can be used '// &
          'are P, S, and A; the keywords are typed in lower case',i)
      else
        call Fail('EC0115','the Young operator contains symbol "'//c// &
          '", which is not allowed')
      endif
      return
    enddo

    !Check the round brackets: they must be balanced and not nested
    k=0
    do i=1,n
      c=W(i:i)
      if (c=='(') then
        if (k==1) then
          call Fail('EC0116','the Young operator contains nested round '// &
            'brackets, which are not allowed',i)
          return
        endif
        k=1
      else if (c==')') then
        if (k==0) then
          call Fail('EC0116','the Young operator contains a right round '// &
            'bracket that has no matching left bracket')
          return
        endif
        k=0
      endif
    enddo
    if (k/=0) then
      call Fail('EC0116','the Young operator contains a left round '// &
        'bracket that has no matching right bracket')
      return
    endif

    if (index(W(1:n),'atom')>0) then
      !Keywords atom-singlet, atom-doublet, etc.
      call ParseAtomKeyword()
    else if (scan(W(1:n),'()')==0) then
      !No round brackets: the expression is a single sum
      call ParseSum(1,n,.true.)
    else
      !A product of factors
      NumFactors=0
      AfterStar=.false.
      i=1
      do while (i<=n)
        c=W(i:i)
        if (c=='*') then
          if ((NumFactors==0).or.AfterStar) then
            call Fail('EC0115','a multiplication sign in the Young operator '// &
              'is misplaced',i)
            return
          endif
          AfterStar=.true.
          i=i+1
          cycle
        endif
        if (c=='(') then
          !The brackets are known to be balanced and not nested
          j=index(W(i+1:n),')')
          if (j==1) then
            call Fail('EC0115','the Young operator contains an empty pair of '// &
              'round brackets')
            return
          endif
          call ParseSum(i+1,i+j-1,.true.)
          if (ErrMsg/=' ') return
          i=i+j+1
        else
          !Whatever stands outside round brackets, up to the next bracket
          m=scan(W(i:n),'()')
          if (m==0) then
            j=n
          else
            j=i+m-2
          endif
          !A multiplication sign right before a bracket separates factors
          if (W(j:j)=='*') j=j-1
          call ParseSum(i,j,.false.)
          if (ErrMsg/=' ') return
          i=j+1
        endif
        NumFactors=NumFactors+1
        AfterStar=.false.
      enddo
      if (AfterStar) then
        call Fail('EC0115','the Young operator ends with a multiplication sign')
        return
      endif
    endif
    if (ErrMsg/=' ') return

    !Shorthand constructs that reduce to the identity produce no
    !factors. The identity is written explicitly if nothing else is left.
    if (OutLen==0) call Append('(1)')

  contains

    subroutine Fail(Code,Text,Pos)
    !Sets the error message and blanks out the result. If Pos is
    !present, a short piece of the expression that begins at position
    !Pos of W is appended to the message.
      character(*), intent(in)      :: Code,Text
      integer, intent(in), optional :: Pos
      integer ps
      ErrMsg='Error '//Code//' in YoungOpExpand: '//Text
      if (present(Pos)) then
        ps=max(1,Pos)
        if (ps<=n) ErrMsg=trim(ErrMsg)//': "'//W(ps:min(n,ps+19))//'"'
      endif
      YExpanded=' '
      OutLen=0
    end subroutine Fail

    subroutine Append(Text)
    !Appends Text to the expanded form of the Young operator
      character(*), intent(in) :: Text
      if (ErrMsg/=' ') return
      if (OutLen+len(Text)>=len(YExpanded)) then
        call Fail('EC0119','the expanded form of the Young operator is too long. '// &
          'It cannot have more than '//trim(IntToStr(len(YExpanded)-1))// &
          ' characters (parameter Glob_YOperatorStrLen in module globvars)')
        return
      endif
      YExpanded(OutLen+1:OutLen+len(Text))=Text
      OutLen=OutLen+len(Text)
    end subroutine Append

    subroutine AppendT(Text)
    !Appends Text to the factor that is being read
      character(*), intent(in) :: Text
      if (ErrMsg/=' ') return
      if (lt+len(Text)>=len(T)) then
        call Fail('EC0119','the expanded form of the Young operator is too long. '// &
          'It cannot have more than '//trim(IntToStr(len(YExpanded)-1))// &
          ' characters (parameter Glob_YOperatorStrLen in module globvars)')
        return
      endif
      T(lt+1:lt+len(Text))=Text
      lt=lt+len(Text)
    end subroutine AppendT

    subroutine FlushT()
    !Writes what has been collected in T in front of a shorthand
    !construct (or after it) to the expanded form as a separate factor.
    !A lone plus sign produces nothing, a lone minus sign produces (-1).
      if (ErrMsg/=' ') return
      if ((lt==0).or.((lt==1).and.(T(1:1)=='+'))) then
        continue
      else if ((lt==1).and.(T(1:1)=='-')) then
        call Append('(-1)')
      else
        call Append('('//T(1:lt)//')')
      endif
      lt=0
    end subroutine FlushT

    subroutine ParseSum(a,b,SumAllowed)
    !Reads W(a:b), which is a sum of terms, and appends the factor(s) it
    !represents to the expanded form. If SumAllowed is .false. then
    !W(a:b) stands outside round brackets in an expression that has
    !round brackets, and it must be a single term with no sign.
      integer, intent(in) :: a,b
      logical, intent(in) :: SumAllowed
      integer ip,jp,NumTerms,NumElems,Perm(2)
      logical HasConstruct,Star
      character(1) ch

      lt=0
      NumTerms=0
      HasConstruct=.false.
      ip=a
      do while (ip<=b)
        !The sign of the term
        ch=W(ip:ip)
        if ((ch=='+').or.(ch=='-')) then
          if (.not.SumAllowed) then
            call Fail('EC0115','outside round brackets the Young operator can '// &
              'only contain products. Enclose every sum in round brackets',a)
            return
          endif
          if (HasConstruct) then
            call Fail('EC0115','a symmetrizer, an antisymmetrizer, or a '// &
              'multiplicity keyword cannot be added to or subtracted from '// &
              'anything; it can only be multiplied',a)
            return
          endif
          call AppendT(ch)
          ip=ip+1
        else if (NumTerms>0) then
          !Cannot happen: a term ends only at a sign or at the end
          call Fail('EC0115','wrong syntax of the Young operator',ip)
          return
        endif
        NumTerms=NumTerms+1
        !The elements of the term
        NumElems=0
        Star=.false.
        do while (ip<=b)
          ch=W(ip:ip)
          if ((ch=='+').or.(ch=='-')) exit
          if (ch=='*') then
            if ((NumElems==0).or.Star) then
              call Fail('EC0115','a multiplication sign in the Young operator '// &
                'is misplaced',ip)
              return
            endif
            Star=.true.
            ip=ip+1
            cycle
          endif
          if (IsDigit(ch)) then
            !A coefficient
            jp=ip
            do while (jp<b)
              if (.not.IsDigit(W(jp+1:jp+1))) exit
              jp=jp+1
            enddo
            if (NumElems>0) then
              call Fail('EC0115','number '//W(ip:min(jp,ip+19))//' in the Young '// &
                'operator is misplaced. A coefficient must be the first item of '// &
                'its term. If it is a part of a particle label then note that a '// &
                'label greater than 9 requires curly brackets, as in P_{5,12} '// &
                'or S_{9,10,11}')
              return
            endif
            if (jp-ip+1>MaxCoeffDigits) then
              call Fail('EC0115','a coefficient in the Young operator has too '// &
                'many digits',ip)
              return
            endif
            if (verify(W(ip:jp),'0')==0) then
              call Fail('EC0115','the Young operator contains a term whose '// &
                'coefficient is zero')
              return
            endif
            call AppendT(W(ip:jp))
            ip=jp+1
          else if (ch=='P') then
            !A permutation
            call ParsePerm(ip,b,Perm,jp)
            if (ErrMsg/=' ') return
            call AppendT('P'//YoungOpIndexToLabel(Perm(1))//YoungOpIndexToLabel(Perm(2)))
            ip=jp
          else if ((ch=='S').or.(ch=='A').or.IsLower(ch)) then
            !A shorthand construct
            if (NumTerms>1) then
              call Fail('EC0115','a symmetrizer, an antisymmetrizer, or a '// &
                'multiplicity keyword cannot be added to or subtracted from '// &
                'anything; it can only be multiplied',a)
              return
            endif
            call FlushT()
            call ParseConstruct(ip,b,jp)
            if (ErrMsg/=' ') return
            HasConstruct=.true.
            Shorthand=.true.
            ip=jp
          else
            call Fail('EC0115','symbol "'//ch//'" in the Young operator is '// &
              'misplaced',ip)
            return
          endif
          if (ErrMsg/=' ') return
          NumElems=NumElems+1
          Star=.false.
        enddo
        if (Star) then
          call Fail('EC0115','a multiplication sign in the Young operator is not '// &
            'followed by anything it can multiply',a)
          return
        endif
        if (NumElems==0) then
          call Fail('EC0115','a sign in the Young operator is not followed by a '// &
            'term',a)
          return
        endif
      enddo
      if (NumTerms==0) then
        call Fail('EC0115','wrong syntax of the Young operator: a factor is empty')
        return
      endif

      if (HasConstruct) then
        call FlushT()
      else
        call Append('('//T(1:lt)//')')
        lt=0
      endif

    end subroutine ParseSum

    subroutine ParsePerm(ip,b,Perm,Next)
    !Reads the permutation that begins at W(ip:ip)=='P' and does not
    !extend beyond W(b:b). The labels of the two particles are returned
    !in Perm, and the position that follows the permutation in Next.
      integer, intent(in)  :: ip,b
      integer, intent(out) :: Perm(2),Next
      integer jb

      Perm=0
      Next=ip
      if (ip+1<=b) then
        if (W(ip+1:ip+1)=='_') then
          !Format P_{i,j}
          call FindBraces(ip+1,b,jb)
          if (ErrMsg/=' ') return
          call ParseSet(ip+3,jb-1,.true.)
          if (ErrMsg/=' ') return
          if (SetSize/=2) then
            call Fail('EC0115','a permutation in the Young operator must have '// &
              'exactly two particle labels separated by a comma, as in '// &
              'P_{5,12}',ip)
            return
          endif
          Perm(1:2)=Set(1:2)
          Next=jb+1
          return
        endif
      endif
      !Format Pij
      if (ip+2>b) then
        call Fail('EC0115','a permutation in the Young operator must be given '// &
          'either as Pij, where i and j are single digits, or as P_{i,j}',ip)
        return
      endif
      if ((.not.IsDigit(W(ip+1:ip+1))).or.(.not.IsDigit(W(ip+2:ip+2)))) then
        call Fail('EC0115','a permutation in the Young operator must be given '// &
          'either as Pij, where i and j are single digits, or as P_{i,j}',ip)
        return
      endif
      Perm(1)=YoungOpLabelToIndex(W(ip+1:ip+1))
      Perm(2)=YoungOpLabelToIndex(W(ip+2:ip+2))
      call CheckLabel(Perm(1),ip)
      call CheckLabel(Perm(2),ip)
      Next=ip+3

    end subroutine ParsePerm

    subroutine ParseConstruct(ip,b,Next)
    !Reads the shorthand construct (a symmetrizer, an antisymmetrizer,
    !or a multiplicity keyword with its set of particles) that begins at
    !W(ip:ip) and does not extend beyond W(b:b), and appends its
    !expansion to the expanded form of the Young operator. Next is the
    !position that follows the construct.
      integer, intent(in)  :: ip,b
      integer, intent(out) :: Next
      integer jp,jb,v,Mult
      character(1) ch

      Next=ip
      ch=W(ip:ip)
      if ((ch=='S').or.(ch=='A')) then
        if (ip+1>b) then
          call Fail('EC0115','letter '//ch//' in the Young operator is not '// &
            'followed by particle labels. A symmetrizer or an antisymmetrizer '// &
            'is given as S234 or A_{2,3,4}')
          return
        endif
        if (W(ip+1:ip+1)=='_') then
          !Format S_{set}
          call FindBraces(ip+1,b,jb)
          if (ErrMsg/=' ') return
          call ParseSet(ip+3,jb-1,.false.)
          if (ErrMsg/=' ') return
          Next=jb+1
        else
          !Format Sijk...
          SetSize=0
          jp=ip+1
          do while (jp<=b)
            if (.not.IsDigit(W(jp:jp))) exit
            v=YoungOpLabelToIndex(W(jp:jp))
            call CheckLabel(v,ip)
            if (ErrMsg/=' ') return
            call AddToSet(v,.false.,ip)
            if (ErrMsg/=' ') return
            jp=jp+1
          enddo
          if (SetSize==0) then
            if (IsLower(W(ip+1:ip+1))) then
              call Fail('EC0115','letter '//ch//' in the Young operator is not '// &
                'followed by particle labels. A symmetrizer or an antisymmetrizer '// &
                'is given as S234 or A_{2,3,4}, and the keywords are typed in '// &
                'lower case',ip)
            else
              call Fail('EC0115','letter '//ch//' in the Young operator is not '// &
                'followed by particle labels. A symmetrizer or an antisymmetrizer '// &
                'is given as S234 or A_{2,3,4}',ip)
            endif
            return
          endif
          Next=jp
        endif
        if (ch=='S') then
          call EmitSym('+',Set,SetSize)
        else
          call EmitSym('-',Set,SetSize)
        endif
      else
        !A multiplicity keyword
        jp=ip
        do while (jp<b)
          if (.not.IsLower(W(jp+1:jp+1))) exit
          jp=jp+1
        enddo
        Mult=MultFromName(W(ip:jp))
        if (Mult==0) then
          call Fail('EC0115','the Young operator contains an unknown keyword "'// &
            W(ip:min(jp,ip+19))//'". The keywords are singlet, doublet, triplet, '// &
            'quartet, quintet, sextet, septet, octet, and nonet, each followed by '// &
            'a set of particles, as in triplet_{2:5}')
          return
        endif
        if (jp+1>b) then
          call Fail('EC0115','keyword '//W(ip:jp)//' in the Young operator must '// &
            'be followed by a set of particles, as in '//W(ip:jp)//'_{2:5}')
          return
        endif
        if (W(jp+1:jp+1)/='_') then
          call Fail('EC0115','keyword '//W(ip:jp)//' in the Young operator must '// &
            'be followed by a set of particles, as in '//W(ip:jp)//'_{2:5}')
          return
        endif
        call FindBraces(jp+1,b,jb)
        if (ErrMsg/=' ') return
        call ParseSet(jp+3,jb-1,.false.)
        if (ErrMsg/=' ') return
        Next=jb+1
        call EmitMultiplet(Mult,W(ip:jp))
      endif

    end subroutine ParseConstruct

    subroutine ParseAtomKeyword()
    !Handles an expression that contains the word "atom". It must be
    !one of the keywords atom-singlet, atom-doublet, ..., atom-nonet and
    !nothing else. An underscore is accepted in place of the hyphen
    !(atom_singlet).
      integer Mult,ip

      Mult=0
      if (n>5) then
        if ((W(1:5)=='atom-').or.(W(1:5)=='atom_')) Mult=MultFromName(W(6:n))
      endif
      if (Mult==0) then
        call Fail('EC0118','the Young operator contains the word "atom", but it '// &
          'is not one of the keywords atom-singlet, atom-doublet, atom-triplet, '// &
          'atom-quartet, atom-quintet, atom-sextet, atom-septet, atom-octet, and '// &
          'atom-nonet. Such a keyword cannot be combined with anything else')
        return
      endif
      if (.not.AtomKeywords) then
        if (NumParticles>3) then
          call Fail('EC0118','keyword '//W(1:n)//' cannot be used with this code. '// &
            'The keywords that begin with "atom-" imply that particle 1 is a '// &
            'nucleus and all other particles are electrons, while here particles '// &
            '1 and 2 are the heavy particles. Give the Young operator explicitly '// &
            'or use constructs such as '//W(6:n)//'_{3:'// &
            trim(IntToStr(NumParticles))//'}')
        else
          call Fail('EC0118','keyword '//W(1:n)//' cannot be used with this code. '// &
            'The keywords that begin with "atom-" imply that particle 1 is a '// &
            'nucleus and all other particles are electrons, while here particles '// &
            '1 and 2 are the heavy particles. Give the Young operator explicitly')
        endif
        return
      endif
      if (NumParticles<2) then
        call Fail('EC0118','keyword '//W(1:n)//' requires at least one electron')
        return
      endif
      SetSize=NumParticles-1
      do ip=1,SetSize
        Set(ip)=ip+1
      enddo
      Shorthand=.true.
      call EmitMultiplet(Mult,W(1:n))

    end subroutine ParseAtomKeyword

    subroutine FindBraces(ip,b,jb)
    !W(ip:ip) is an underscore. Checks that a left curly bracket
    !follows it and returns the position of the matching right curly
    !bracket, which may not be beyond W(b:b), in jb.
      integer, intent(in)  :: ip,b
      integer, intent(out) :: jb
      integer kb
      logical LeftBrace

      jb=0
      LeftBrace=.false.
      if (ip+1<=b) LeftBrace=(W(ip+1:ip+1)=='{')
      if (.not.LeftBrace) then
        call Fail('EC0115','an underscore in the Young operator must be followed '// &
          'by a set of particles in curly brackets, as in P_{5,12}',ip-1)
        return
      endif
      kb=index(W(ip+2:b),'}')
      if (kb==0) then
        call Fail('EC0115','a left curly bracket in the Young operator has no '// &
          'matching right curly bracket',ip-1)
        return
      endif
      jb=ip+1+kb

    end subroutine FindBraces

    subroutine ParseSet(a,b,ForPerm)
    !Reads the content of a pair of curly brackets, W(a:b), which is a
    !list of particle labels separated by commas, and places the labels
    !in Set(1:SetSize). If ForPerm is .false. then a range of labels,
    !i:j, is allowed in place of a label, and a label may not be
    !repeated. If ForPerm is .true. (the labels of a permutation) then
    !ranges are not allowed, while equal labels are (Pii is the
    !identity).
      integer, intent(in) :: a,b
      logical, intent(in) :: ForPerm
      integer ip,v,v1,v2

      SetSize=0
      if (a>b) then
        call Fail('EC0115','the Young operator contains an empty pair of curly '// &
          'brackets')
        return
      endif
      ip=a
      do
        call ReadLabel(ip,b,v1)
        if (ErrMsg/=' ') return
        v2=v1
        if (ip<=b) then
          if (W(ip:ip)==':') then
            if (ForPerm) then
              call Fail('EC0115','a permutation in the Young operator must have '// &
                'exactly two particle labels separated by a comma, as in '// &
                'P_{5,12}',max(1,a-3))
              return
            endif
            ip=ip+1
            call ReadLabel(ip,b,v2)
            if (ErrMsg/=' ') return
          endif
        endif
        call CheckLabel(v1,max(1,a-3))
        call CheckLabel(v2,max(1,a-3))
        if (ErrMsg/=' ') return
        if (v2<v1) then
          call Fail('EC0117','in a range of particle labels, i:j, the first '// &
            'label cannot be greater than the second one',max(1,a-3))
          return
        endif
        do v=v1,v2
          call AddToSet(v,ForPerm,max(1,a-3))
          if (ErrMsg/=' ') return
        enddo
        if (ip>b) exit
        if (W(ip:ip)/=',') then
          call Fail('EC0115','symbol "'//W(ip:ip)//'" inside curly brackets in '// &
            'the Young operator is misplaced. Curly brackets may only contain '// &
            'particle labels separated by commas (and ranges of labels, such as '// &
            '2:5)',max(1,a-3))
          return
        endif
        ip=ip+1
      enddo

    end subroutine ParseSet

    subroutine ReadLabel(ip,b,v)
    !Reads the particle label (an unsigned integer) that begins at
    !W(ip:ip) and does not extend beyond W(b:b). On return ip is the
    !position that follows the label.
      integer, intent(inout) :: ip
      integer, intent(in)    :: b
      integer, intent(out)   :: v
      integer jp

      v=0
      jp=ip
      do while (jp<=b)
        if (.not.IsDigit(W(jp:jp))) exit
        if (jp-ip<6) v=10*v+YoungOpLabelToIndex(W(jp:jp))
        jp=jp+1
      enddo
      if (jp==ip) then
        call Fail('EC0115','a particle label is missing inside curly brackets in '// &
          'the Young operator. Curly brackets may only contain particle labels '// &
          'separated by commas (and ranges of labels, such as 2:5)',max(1,ip-4))
        return
      endif
      if (jp-ip>6) v=huge(v)
      ip=jp

    end subroutine ReadLabel

    subroutine CheckLabel(v,Pos)
    !Checks that v is a valid particle label. Pos is the position in W
    !that is shown in the error message.
      integer, intent(in) :: v,Pos

      if (ErrMsg/=' ') return
      if (v<1) then
        call Fail('EC0117','particle label 0 in the Young operator is wrong; the '// &
          'particles are numbered beginning from 1. Note that a label greater '// &
          'than 9 requires curly brackets, as in P_{5,12} or S_{9,10,11}',Pos)
      else if (v>NumParticles) then
        if (v==huge(v)) then
          call Fail('EC0117','a particle label in the Young operator exceeds the '// &
            'number of particles in the system, '//trim(IntToStr(NumParticles))// &
            '',Pos)
        else
          call Fail('EC0117','particle label '//trim(IntToStr(v))//' in the Young '// &
            'operator exceeds the number of particles in the system, '// &
            trim(IntToStr(NumParticles))//'',Pos)
        endif
      endif

    end subroutine CheckLabel

    subroutine AddToSet(v,RepeatAllowed,Pos)
    !Adds particle label v to the current set of particles
      integer, intent(in) :: v,Pos
      logical, intent(in) :: RepeatAllowed
      integer is

      if (.not.RepeatAllowed) then
        do is=1,SetSize
          if (Set(is)==v) then
            call Fail('EC0117','particle label '//trim(IntToStr(v))//' appears more '// &
              'than once in a set of particles in the Young operator',Pos)
            return
          endif
        enddo
      endif
      if (SetSize>=size(Set)) then
        call Fail('EC0115','there are too many particle labels in a pair of curly '// &
          'brackets in the Young operator',Pos)
        return
      endif
      SetSize=SetSize+1
      Set(SetSize)=v

    end subroutine AddToSet

    subroutine EmitSym(Sgn,Labels,NumLabels)
    !Appends the symmetrizer (Sgn='+') or the antisymmetrizer (Sgn='-')
    !over particles Labels(1:NumLabels) to the expanded form of the
    !Young operator. Nothing is appended if there is just one particle.
      character(1), intent(in) :: Sgn
      integer, intent(in)      :: NumLabels
      integer, intent(in)      :: Labels(NumLabels)
      integer is,js

      do is=2,NumLabels
        call Append('(1')
        do js=1,is-1
          call Append(Sgn//'P'//YoungOpIndexToLabel(Labels(js))// &
                      YoungOpIndexToLabel(Labels(is)))
        enddo
        call Append(')')
      enddo

    end subroutine EmitSym

    subroutine EmitMultiplet(Mult,Keyword)
    !Appends the Young operator of the particles in Set(1:SetSize)
    !(identical particles with spin 1/2) in a state of multiplicity Mult
    !to the expanded form. Keyword is what the user wrote; it is only
    !used in the error message.
      integer, intent(in)      :: Mult
      character(*), intent(in) :: Keyword
      integer NumPairs,is,NumCol
      integer Col(YoungOpMaxLabel)

      if (ErrMsg/=' ') return
      if ((SetSize<Mult-1).or.(mod(SetSize-Mult+1,2)/=0)) then
        if (index(Keyword,'atom')==1) then
          call Fail('EC0118','keyword '//Keyword//' cannot be used for this system: '// &
            'it has '//trim(IntToStr(SetSize))//' electron(s) (all particles but the '// &
            'first one), and a state of this multiplicity is not possible for this '// &
            'number of electrons')
        else
          call Fail('EC0118','keyword '//Keyword//' in the Young operator is applied '// &
            'to '//trim(IntToStr(SetSize))//' particle(s), but a state of this '// &
            'multiplicity is not possible for this number of particles with '// &
            'spin 1/2')
        endif
        return
      endif
      NumPairs=(SetSize-Mult+1)/2
      !Symmetrizers over the rows of the Young tableau
      do is=1,NumPairs
        call Append('(1+P'//YoungOpIndexToLabel(Set(2*is-1))// &
                    YoungOpIndexToLabel(Set(2*is))//')')
      enddo
      !Antisymmetrizer over the first column
      NumCol=0
      do is=1,NumPairs
        NumCol=NumCol+1
        Col(NumCol)=Set(2*is-1)
      enddo
      do is=2*NumPairs+1,SetSize
        NumCol=NumCol+1
        Col(NumCol)=Set(is)
      enddo
      call EmitSym('-',Col,NumCol)
      !Antisymmetrizer over the second column
      NumCol=0
      do is=1,NumPairs
        NumCol=NumCol+1
        Col(NumCol)=Set(2*is)
      enddo
      call EmitSym('-',Col,NumCol)

    end subroutine EmitMultiplet

  end subroutine YoungOpExpand


  subroutine YoungOpToText(YExpanded,Text)
!Subroutine YoungOpToText converts the expanded form of the Young
!operator, YExpanded, into a string that is convenient to read: the
!permutations of particles whose numbers exceed 9 are written as
!P_{i,j}, all others as Pij. If Text is too short to hold the result
!then the result is cut and ends with three dots.
    character(*), intent(in)  :: YExpanded
    character(*), intent(out) :: Text
    integer i,n,k,p,q,lp
    character(32) Piece
    logical Cut

    Text=' '
    n=len_trim(YExpanded)
    k=0
    Cut=.false.
    i=1
    do while (i<=n)
      Piece=YExpanded(i:i)
      lp=1
      if ((YExpanded(i:i)=='P').and.(i+2<=n)) then
        p=YoungOpLabelToIndex(YExpanded(i+1:i+1))
        q=YoungOpLabelToIndex(YExpanded(i+2:i+2))
        if ((p>9).or.(q>9)) then
          Piece='P_{'//trim(IntToStr(p))//','//trim(IntToStr(q))//'}'
        else
          Piece=YExpanded(i:i+2)
        endif
        lp=len_trim(Piece)
        i=i+2
      endif
      if (k+lp>len(Text)) then
        Cut=.true.
        exit
      endif
      Text(k+1:k+lp)=Piece(1:lp)
      k=k+lp
      i=i+1
    enddo
    if (Cut.and.(len(Text)>=3)) then
      k=min(k,len(Text)-3)
      Text(k+1:)='...'
    endif

  end subroutine YoungOpToText


  subroutine YoungOpPrintMsg(Unit,Msg)
!Subroutine YoungOpPrintMsg writes a (long) message Msg to unit Unit,
!breaking it at blanks into lines of at most 76 characters. Each line
!begins with a blank.
    integer, intent(in)      :: Unit
    character(*), intent(in) :: Msg
    integer, parameter :: Width=76
    integer i,j,n

    n=len_trim(Msg)
    i=1
    do while (i<=n)
      if (Msg(i:i)==' ') then
        i=i+1
        cycle
      endif
      j=min(n,i+Width-1)
      if (j<n) then
        !Break the line at the last blank, if there is one
        do while ((j>i).and.(Msg(j+1:j+1)/=' '))
          j=j-1
        enddo
        if (j==i) j=min(n,i+Width-1)
      endif
      write(Unit,'(1x,a)') Msg(i:j)
      i=j+1
    enddo

  end subroutine YoungOpPrintMsg


  function MultFromName(Name) result(Mult)
!Returns the multiplicity that has name Name (1 for singlet, 2 for
!doublet, etc.), or zero if there is no such name
    character(*), intent(in) :: Name
    integer :: Mult
    integer i

    Mult=0
    do i=1,NumMultNames
      if (Name==trim(MultNames(i))) Mult=i
    enddo

  end function MultFromName


  function IntToStr(i) result(Str)
!Returns integer i as a left-adjusted string
    integer, intent(in) :: i
    character(12) :: Str

    write(Str,'(i12)') i
    Str=adjustl(Str)

  end function IntToStr


  function IsDigit(c) result(Res)
    character(1), intent(in) :: c
    logical :: Res
    Res=(index('0123456789',c)>0)
  end function IsDigit


  function IsLower(c) result(Res)
    character(1), intent(in) :: c
    logical :: Res
    Res=(index('abcdefghijklmnopqrstuvwxyz',c)>0)
  end function IsLower


  function IsBlank(c) result(Res)
!A blank, a tabulation symbol, and a carriage return symbol (which a
!file that came from Windows has at the end of each line) all count as
!blanks
    character(1), intent(in) :: c
    logical :: Res
    Res=((c==' ').or.(c==achar(9)).or.(c==achar(13)))
  end function IsBlank

end module youngop
