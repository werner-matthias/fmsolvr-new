0000000000402810 <void linear_accumulate<UpperTriangularArrayRowMajor<SuperSIMD<double __vector(4), 1u>,
  402810:	48 8b 02             	mov    (%rdx),%rax
  402813:	48 8d 51 02          	lea    0x2(%rcx),%rdx
  402817:	48 83 c1 01          	add    $0x1,%rcx
  40281b:	48 0f af d1          	imul   %rcx,%rdx
  40281f:	c5 fd 28 0e          	vmovapd (%rsi),%ymm1
  402823:	c5 fd 28 07          	vmovapd (%rdi),%ymm0
  402827:	c5 f5 58 c9          	vaddpd %ymm1,%ymm1,%ymm1
  40282b:	c5 fd 58 c0          	vaddpd %ymm0,%ymm0,%ymm0
  40282f:	48 d1 ea             	shr    %rdx
  402832:	48 c1 e2 05          	shl    $0x5,%rdx
  402836:	48 01 c2             	add    %rax,%rdx
  402839:	48 39 c2             	cmp    %rax,%rdx
  40283c:	74 1c                	je     40285a <void linear_accumulate<
  40283e:	c5 f5 59 c8          	vmulpd %ymm0,%ymm1,%ymm1
  402842:	66 0f 1f 44 00 00    	nopw   0x0(%rax,%rax,1)
  402848:	c5 f5 58 00          	vaddpd (%rax),%ymm1,%ymm0
  40284c:	48 83 c0 20          	add    $0x20,%rax
  402850:	c5 fd 29 40 e0       	vmovapd %ymm0,-0x20(%rax)
  402855:	48 39 c2             	cmp    %rax,%rdx
  402858:	75 ee                	jne    402848 <void linear_accumulate<
  40285a:	c5 f8 77             	vzeroupper 
  40285d:	c3                   	retq   
  40285e:	66 90                	xchg   %ax,%ax

