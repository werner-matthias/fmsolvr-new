0000000000402810 <void linear_accumulate<UpperTriangularArrayRowMajor<std::complex<SuperSIMD<double __vector(4), 1u> >,
  402810:	c5 fd 28 17          	vmovapd (%rdi),%ymm2
  402814:	c5 fd 28 4f 20       	vmovapd 0x20(%rdi),%ymm1
  402819:	48 8d 79 02          	lea    0x2(%rcx),%rdi
  40281d:	48 83 c1 01          	add    $0x1,%rcx
  402821:	48 0f af f9          	imul   %rcx,%rdi
  402825:	c5 fd 28 06          	vmovapd (%rsi),%ymm0
  402829:	c5 ed 58 d2          	vaddpd %ymm2,%ymm2,%ymm2
  40282d:	48 8b 32             	mov    (%rdx),%rsi
  402830:	c5 f5 58 c9          	vaddpd %ymm1,%ymm1,%ymm1
  402834:	c5 fd 58 c0          	vaddpd %ymm0,%ymm0,%ymm0
  402838:	48 d1 ef             	shr    %rdi
  40283b:	48 c1 e7 06          	shl    $0x6,%rdi
  40283f:	48 01 f7             	add    %rsi,%rdi
  402842:	48 39 f7             	cmp    %rsi,%rdi
  402845:	74 3b                	je     402882 <void linear_accumulate<
  402847:	48 8d 4e 20          	lea    0x20(%rsi),%rcx
  40284b:	48 89 f0             	mov    %rsi,%rax
  40284e:	c5 fd 59 d2          	vmulpd %ymm2,%ymm0,%ymm2
  402852:	c5 fd 59 c9          	vmulpd %ymm1,%ymm0,%ymm1
  402856:	66 2e 0f 1f 84 00 00 	nopw   %cs:0x0(%rax,%rax,1)
  40285d:	00 00 00 
  402860:	c5 ed 58 00          	vaddpd (%rax),%ymm2,%ymm0
  402864:	48 89 c2             	mov    %rax,%rdx
  402867:	48 83 c0 40          	add    $0x40,%rax
  40286b:	48 29 f2             	sub    %rsi,%rdx
  40286e:	c5 fd 29 40 c0       	vmovapd %ymm0,-0x40(%rax)
  402873:	48 39 c7             	cmp    %rax,%rdi
  402876:	c5 f5 58 04 0a       	vaddpd (%rdx,%rcx,1),%ymm1,%ymm0
  40287b:	c5 fd 29 04 0a       	vmovapd %ymm0,(%rdx,%rcx,1)
  402880:	75 de                	jne    402860 <void linear_accumulate<
  402882:	c5 f8 77             	vzeroupper 
  402885:	c3                   	retq   
  402886:	66 2e 0f 1f 84 00 00 	nopw   %cs:0x0(%rax,%rax,1)
  40288d:	00 00 00 

