00000000004027c0 <void linear_accumulate<UpperTriangularArrayRowMajor<std::complex<SuperSIMD<double, 1u> >,
  4027c0:	c5 fb 10 17          	vmovsd (%rdi),%xmm2
  4027c4:	c5 fb 10 4f 08       	vmovsd 0x8(%rdi),%xmm1
  4027c9:	48 8d 79 02          	lea    0x2(%rcx),%rdi
  4027cd:	48 83 c1 01          	add    $0x1,%rcx
  4027d1:	48 0f af f9          	imul   %rcx,%rdi
  4027d5:	c5 fb 10 06          	vmovsd (%rsi),%xmm0
  4027d9:	c5 eb 58 d2          	vaddsd %xmm2,%xmm2,%xmm2
  4027dd:	48 8b 32             	mov    (%rdx),%rsi
  4027e0:	c5 f3 58 c9          	vaddsd %xmm1,%xmm1,%xmm1
  4027e4:	c5 fb 58 c0          	vaddsd %xmm0,%xmm0,%xmm0
  4027e8:	48 d1 ef             	shr    %rdi
  4027eb:	48 c1 e7 04          	shl    $0x4,%rdi
  4027ef:	48 01 f7             	add    %rsi,%rdi
  4027f2:	48 39 f7             	cmp    %rsi,%rdi
  4027f5:	74 3b                	je     402832 <void linear_accumulate<
  4027f7:	c5 fb 59 d2          	vmulsd %xmm2,%xmm0,%xmm2
  4027fb:	48 89 f0             	mov    %rsi,%rax
  4027fe:	c5 fb 59 c9          	vmulsd %xmm1,%xmm0,%xmm1
  402802:	48 8d 4e 08          	lea    0x8(%rsi),%rcx
  402806:	66 2e 0f 1f 84 00 00 	nopw   %cs:0x0(%rax,%rax,1)
  40280d:	00 00 00 
  402810:	c5 eb 58 00          	vaddsd (%rax),%xmm2,%xmm0
  402814:	48 89 c2             	mov    %rax,%rdx
  402817:	48 83 c0 10          	add    $0x10,%rax
  40281b:	48 29 f2             	sub    %rsi,%rdx
  40281e:	c5 fb 11 40 f0       	vmovsd %xmm0,-0x10(%rax)
  402823:	48 39 c7             	cmp    %rax,%rdi
  402826:	c5 f3 58 04 0a       	vaddsd (%rdx,%rcx,1),%xmm1,%xmm0
  40282b:	c5 fb 11 04 0a       	vmovsd %xmm0,(%rdx,%rcx,1)
  402830:	75 de                	jne    402810 <void linear_accumulate<
  402832:	f3 c3                	repz retq 
  402834:	66 2e 0f 1f 84 00 00 	nopw   %cs:0x0(%rax,%rax,1)
  40283b:	00 00 00 
  40283e:	66 90                	xchg   %ax,%ax

