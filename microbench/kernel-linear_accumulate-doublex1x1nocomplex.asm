00000000004027b0 <void linear_accumulate<UpperTriangularArrayRowMajor<SuperSIMD<double, 1u>,
  4027b0:	48 8b 02             	mov    (%rdx),%rax
  4027b3:	48 8d 51 02          	lea    0x2(%rcx),%rdx
  4027b7:	48 83 c1 01          	add    $0x1,%rcx
  4027bb:	48 0f af d1          	imul   %rcx,%rdx
  4027bf:	c5 fb 10 16          	vmovsd (%rsi),%xmm2
  4027c3:	c5 fb 10 07          	vmovsd (%rdi),%xmm0
  4027c7:	c5 eb 58 d2          	vaddsd %xmm2,%xmm2,%xmm2
  4027cb:	c5 fb 58 c0          	vaddsd %xmm0,%xmm0,%xmm0
  4027cf:	48 d1 ea             	shr    %rdx
  4027d2:	4c 8d 14 d0          	lea    (%rax,%rdx,8),%r10
  4027d6:	49 39 c2             	cmp    %rax,%r10
  4027d9:	0f 84 0c 01 00 00    	je     4028eb <void linear_accumulate<
  4027df:	48 8d 70 08          	lea    0x8(%rax),%rsi
  4027e3:	48 89 c2             	mov    %rax,%rdx
  4027e6:	4d 89 d1             	mov    %r10,%r9
  4027e9:	c5 eb 59 d0          	vmulsd %xmm0,%xmm2,%xmm2
  4027ed:	83 e2 1f             	and    $0x1f,%edx
  4027f0:	49 29 f1             	sub    %rsi,%r9
  4027f3:	48 c1 ea 03          	shr    $0x3,%rdx
  4027f7:	49 c1 e9 03          	shr    $0x3,%r9
  4027fb:	48 f7 da             	neg    %rdx
  4027fe:	49 83 c1 01          	add    $0x1,%r9
  402802:	83 e2 03             	and    $0x3,%edx
  402805:	4c 89 c9             	mov    %r9,%rcx
  402808:	49 39 d1             	cmp    %rdx,%r9
  40280b:	49 0f 46 d1          	cmovbe %r9,%rdx
  40280f:	49 83 f9 04          	cmp    $0x4,%r9
  402813:	0f 87 df 00 00 00    	ja     4028f8 <void linear_accumulate<
  402819:	c5 eb 58 00          	vaddsd (%rax),%xmm2,%xmm0
  40281d:	48 83 f9 01          	cmp    $0x1,%rcx
  402821:	c5 fb 11 00          	vmovsd %xmm0,(%rax)
  402825:	76 36                	jbe    40285d <void linear_accumulate<
  402827:	c5 eb 58 40 08       	vaddsd 0x8(%rax),%xmm2,%xmm0
  40282c:	48 8d 70 10          	lea    0x10(%rax),%rsi
  402830:	48 83 f9 02          	cmp    $0x2,%rcx
  402834:	c5 fb 11 40 08       	vmovsd %xmm0,0x8(%rax)
  402839:	76 22                	jbe    40285d <void linear_accumulate<
  40283b:	c5 eb 58 40 10       	vaddsd 0x10(%rax),%xmm2,%xmm0
  402840:	48 8d 70 18          	lea    0x18(%rax),%rsi
  402844:	48 83 f9 03          	cmp    $0x3,%rcx
  402848:	c5 fb 11 40 10       	vmovsd %xmm0,0x10(%rax)
  40284d:	76 0e                	jbe    40285d <void linear_accumulate<
  40284f:	c5 eb 58 40 18       	vaddsd 0x18(%rax),%xmm2,%xmm0
  402854:	48 8d 70 20          	lea    0x20(%rax),%rsi
  402858:	c5 fb 11 40 18       	vmovsd %xmm0,0x18(%rax)
  40285d:	49 39 c9             	cmp    %rcx,%r9
  402860:	0f 84 8a 00 00 00    	je     4028f0 <void linear_accumulate<
  402866:	49 29 c9             	sub    %rcx,%r9
  402869:	4c 89 cf             	mov    %r9,%rdi
  40286c:	48 c1 ef 02          	shr    $0x2,%rdi
  402870:	4c 8d 04 bd 00 00 00 	lea    0x0(,%rdi,4),%r8
  402877:	00 
  402878:	4d 85 c0             	test   %r8,%r8
  40287b:	74 36                	je     4028b3 <void linear_accumulate<
  40287d:	48 8d 0c c8          	lea    (%rax,%rcx,8),%rcx
  402881:	31 d2                	xor    %edx,%edx
  402883:	31 c0                	xor    %eax,%eax
  402885:	c5 fb 12 ca          	vmovddup %xmm2,%xmm1
  402889:	c4 e3 75 18 c9 01    	vinsertf128 $0x1,%xmm1,%ymm1,%ymm1
  40288f:	90                   	nop
  402890:	c5 f5 58 04 01       	vaddpd (%rcx,%rax,1),%ymm1,%ymm0
  402895:	48 83 c2 01          	add    $0x1,%rdx
  402899:	c5 fd 29 04 01       	vmovapd %ymm0,(%rcx,%rax,1)
  40289e:	48 83 c0 20          	add    $0x20,%rax
  4028a2:	48 39 d7             	cmp    %rdx,%rdi
  4028a5:	77 e9                	ja     402890 <void linear_accumulate<
  4028a7:	4a 8d 34 c6          	lea    (%rsi,%r8,8),%rsi
  4028ab:	4d 39 c1             	cmp    %r8,%r9
  4028ae:	74 38                	je     4028e8 <void linear_accumulate<
  4028b0:	c5 f8 77             	vzeroupper 
  4028b3:	c5 eb 58 06          	vaddsd (%rsi),%xmm2,%xmm0
  4028b7:	48 8d 46 08          	lea    0x8(%rsi),%rax
  4028bb:	49 39 c2             	cmp    %rax,%r10
  4028be:	c5 fb 11 06          	vmovsd %xmm0,(%rsi)
  4028c2:	74 27                	je     4028eb <void linear_accumulate<
  4028c4:	c5 eb 58 46 08       	vaddsd 0x8(%rsi),%xmm2,%xmm0
  4028c9:	48 8d 46 10          	lea    0x10(%rsi),%rax
  4028cd:	49 39 c2             	cmp    %rax,%r10
  4028d0:	c5 fb 11 46 08       	vmovsd %xmm0,0x8(%rsi)
  4028d5:	74 39                	je     402910 <void linear_accumulate<
  4028d7:	c5 eb 58 56 10       	vaddsd 0x10(%rsi),%xmm2,%xmm2
  4028dc:	c5 fb 11 56 10       	vmovsd %xmm2,0x10(%rsi)
  4028e1:	c3                   	retq   
  4028e2:	66 0f 1f 44 00 00    	nopw   0x0(%rax,%rax,1)
  4028e8:	c5 f8 77             	vzeroupper 
  4028eb:	f3 c3                	repz retq 
  4028ed:	0f 1f 00             	nopl   (%rax)
  4028f0:	f3 c3                	repz retq 
  4028f2:	66 0f 1f 44 00 00    	nopw   0x0(%rax,%rax,1)
  4028f8:	48 85 d2             	test   %rdx,%rdx
  4028fb:	75 15                	jne    402912 <void linear_accumulate<
  4028fd:	31 c9                	xor    %ecx,%ecx
  4028ff:	48 89 c6             	mov    %rax,%rsi
  402902:	e9 5f ff ff ff       	jmpq   402866 <void linear_accumulate<
  402907:	66 0f 1f 84 00 00 00 	nopw   0x0(%rax,%rax,1)
  40290e:	00 00 
  402910:	f3 c3                	repz retq 
  402912:	48 89 d1             	mov    %rdx,%rcx
  402915:	e9 ff fe ff ff       	jmpq   402819 <void linear_accumulate<
  40291a:	66 0f 1f 44 00 00    	nopw   0x0(%rax,%rax,1)

